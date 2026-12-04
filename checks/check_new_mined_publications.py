#!/usr/bin/env python3

import argparse
import configparser
import csv
import re
import sys
from datetime import date
from pathlib import Path

import MySQLdb
import MySQLdb.cursors

"""
Description:
    Check G2P records for mined publications added after the record's last curator update.
    Only live, non-deleted records and associations with status 'mined' are included.
    By default, it only checks records in the DD panel.

Options:
    --config     : Config file with connection details to the G2P database (mandatory)
                   File format is the following:
                       [g2p_database]
                       host = <>
                       port = <>
                       user = <>
                       password = <>
                       name = <>
    --confidence : Record confidence to check (optional, default=limited)
    --panel      : Panel name from the panel table (optional, default=DD)
    --date-cutoff : Reports mined publications added on or after the specified date in YYYY-MM-DD format (optional)
    --output-dir : Directory where the CSV report is saved (mandatory)

How to run the script:
    python check_new_mined_publications.py --config /path/to/config.ini --output-dir /path/to/reports

Output:
    Writes new_mined_publications_<panel>_<confidence>.csv.
"""


REPORT_COLUMNS = (
    "g2p_id",
    "gene",
    "disease",
    "confidence",
    "record_last_update",
    "total_mined_publications",
    "new_pmid",
    "date_added",
)

CONFIDENCE_QUERY = """
    SELECT a.id, a.value
    FROM attrib a
    JOIN attrib_type t ON t.id = a.type_id
    WHERE t.code = 'confidence_category'
      AND t.is_deleted = 0 AND a.is_deleted = 0
    ORDER BY a.value
"""

PANELS_QUERY = """
    SELECT id, name FROM panel ORDER BY name
"""

PUBLICATIONS_QUERY = """
    SELECT s.stable_id AS g2p_id, l.name AS gene, d.name AS disease,
           a.value AS confidence, DATE(lgd.date_review) AS record_last_update,
           (
               SELECT COUNT(*) FROM lgd_mined_publication total
               WHERE total.lgd_id = lgd.id AND total.status = 'mined'
           ) AS total_mined_publications,
           mp.pmid AS new_pmid, DATE(created.date_added) AS date_added
    FROM locus_genotype_disease lgd
    JOIN g2p_stableid s ON s.id = lgd.stable_id
    JOIN locus l ON l.id = lgd.locus_id
    JOIN disease d ON d.id = lgd.disease_id
    JOIN attrib a ON a.id = lgd.confidence_id
    JOIN lgd_mined_publication lmp ON lmp.lgd_id = lgd.id
    JOIN mined_publication mp ON mp.id = lmp.mined_publication_id
    LEFT JOIN (
        SELECT id, lgd_id, MIN(history_date) AS date_added
        FROM gene2phenotype_app_historicallgdminedpublication
        WHERE history_type = '+'
        GROUP BY id, lgd_id
    ) created ON created.id = lmp.id AND created.lgd_id = lmp.lgd_id
    WHERE lgd.confidence_id = %s
      AND EXISTS (
          SELECT 1 FROM lgd_panel lp
          WHERE lp.lgd_id = lgd.id AND lp.panel_id = %s AND lp.is_deleted = 0
      )
      AND lgd.is_deleted = 0 AND s.is_deleted = 0 AND s.is_live = 1
      AND lmp.status = 'mined'
      AND (%s IS NULL OR created.date_added >= %s)
      AND (
          lgd.date_review IS NULL
          OR created.date_added IS NULL
          OR created.date_added > lgd.date_review
      )
      AND NOT EXISTS (
          SELECT 1
          FROM lgd_publication lp
          JOIN publication p ON p.id = lp.publication_id
          WHERE lp.lgd_id = lgd.id AND lp.is_deleted = 0 AND p.pmid = mp.pmid
      )
    ORDER BY s.stable_id, created.date_added, mp.pmid
"""


def read_database_config(path: Path) -> dict:
    """
    Read and validate the G2P database connection settings.

    Args:
        path (Path): INI config file containing a g2p_database section

    Returns:
        dict: Connection settings for MySQLdb.connect
    """
    config = configparser.ConfigParser(interpolation=None)
    with path.open(encoding="utf-8") as handle:
        config.read_file(handle)
    if "g2p_database" not in config:
        raise ValueError("'g2p_database' missing from config file")

    section = config["g2p_database"]
    required = ("host", "port", "name", "user", "password")
    missing = [key for key in required if key not in section]
    if missing:
        raise ValueError("Missing database settings: " + ", ".join(missing))
    empty = [key for key in required if not section[key].strip()]
    if empty:
        raise ValueError("Empty database settings: " + ", ".join(empty))
    try:
        port = section.getint("port")
    except ValueError:
        raise ValueError("Database port must be an integer") from None
    if not 1 <= port <= 65535:
        raise ValueError("Database port must be between 1 and 65535")

    return {
        "host": section["host"],
        "port": port,
        "db": section["name"],
        "user": section["user"],
        "passwd": section["password"],
        "charset": "utf8mb4",
    }


def check_publications(
    cursor, confidence: str, panel: str = "DD", date_cutoff: date | None = None
) -> list[dict]:
    """
    Validate the confidence and panel, then find records with new mined publications.
    Only records with a non-deleted link to the selected panel are checked.
    Records without date_review and associations without creation history
    are also flagged.

    Args:
        cursor (MySQLdb.cursors.DictCursor): Cursor with read access to the G2P database
        confidence (str): Confidence value to select from the active database attributes
        panel (str): Panel name from the panel table (default: DD)
        date_cutoff (date | None): Inclusive date added cutoff (default: no cutoff)

    Returns:
        list[dict]: Matching record-PMID pairs with dates and total mined publication counts
    """
    cursor.execute(CONFIDENCE_QUERY)
    confidences = {row["value"]: row["id"] for row in cursor.fetchall()}
    if confidence not in confidences:
        available = ", ".join(confidences) or "none"
        raise ValueError(
            f"Unknown confidence '{confidence}'. Available values: {available}"
        )
    cursor.execute(PANELS_QUERY)
    panels = {row["name"]: row["id"] for row in cursor.fetchall()}
    if panel not in panels:
        available = ", ".join(panels) or "none"
        raise ValueError(f"Unknown panel '{panel}'. Available panels: {available}")
    cutoff = date_cutoff.isoformat() if date_cutoff is not None else None
    cursor.execute(
        PUBLICATIONS_QUERY, (confidences[confidence], panels[panel], cutoff, cutoff)
    )
    return list(cursor.fetchall())


def parse_date_cutoff(value: str) -> date:
    """
    Validate a date cutoff in YYYY-MM-DD format.

    Args:
        value (str): Date supplied on the command line

    Returns:
        date: Validated date cutoff
    """
    try:
        parsed = date.fromisoformat(value)
        if parsed.isoformat() == value:
            return parsed
    except ValueError:
        pass
    raise argparse.ArgumentTypeError("Date cutoff must be a valid date in YYYY-MM-DD format")


def write_report(
    output_dir: Path, rows: list[dict], panel: str, confidence: str
) -> Path:
    """
    Write the matching publications to a CSV, including a header if there are no matches.

    Args:
        output_dir (Path): Directory where the CSV report is saved
        rows (list[dict]): Matching record-PMID pairs returned by check_publications
        panel (str): Selected panel name to include in the filename
        confidence (str): Selected confidence to include in the filename

    Returns:
        Path: Path to the CSV report
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    panel_label = re.sub(r"[^A-Za-z0-9._-]+", "_", panel).strip("._-") or "panel"
    confidence_label = (
        re.sub(r"[^A-Za-z0-9._-]+", "_", confidence).strip("._-") or "confidence"
    )
    output_file = output_dir / f"new_mined_publications_{panel_label}_{confidence_label}.csv"
    with output_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=REPORT_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    return output_file


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config", type=Path, required=True,
        help="INI file containing [g2p_database]: host, port, name, user, password",
    )
    parser.add_argument(
        "--confidence", default="limited", help="Record confidence (default: limited)",
    )
    parser.add_argument(
        "--panel", default="DD",
        help="Panel name from the panel table (default: DD, Developmental disorders)",
    )
    parser.add_argument(
        "--date-cutoff", type=parse_date_cutoff,
        help="Only report publications added on or after YYYY-MM-DD (default: no cutoff)",
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="Directory for the CSV report",
    )
    args = parser.parse_args(argv)

    try:
        connection = MySQLdb.connect(**read_database_config(args.config))
        try:
            cursor = connection.cursor(MySQLdb.cursors.DictCursor)
            try:
                rows = check_publications(
                    cursor, args.confidence, args.panel, args.date_cutoff
                )
            finally:
                cursor.close()
        finally:
            connection.close()
        output_file = write_report(args.output_dir, rows, args.panel, args.confidence)
    except (OSError, ValueError, configparser.Error, MySQLdb.Error) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    record_count = len({row["g2p_id"] for row in rows})
    print(
        f"Found {len(rows)} new mined publication associations across "
        f"{record_count} {args.confidence} records in panel {args.panel}. "
        f"Report: {output_file}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
