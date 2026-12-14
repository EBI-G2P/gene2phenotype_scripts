#!/usr/bin/env python3

import argparse
import os
import io
import re
import sys
from datetime import date, datetime
import requests
import csv
from openpyxl import Workbook, load_workbook
from typing import Any, Optional, Tuple
from configparser import ConfigParser
from pathlib import Path


# Mapping terms to GenCC IDs
allelic_requirement = {
    "biallelic_autosomal": "HP:0000007",
    "monoallelic_autosomal": "HP:0000006",
    "monoallelic_X": "HP:0001417",
    "monoallelic_X_hemizygous": "HP:0001417",
    "monoallelic_Y_hemizygous": "HP:0001450",
    "monoallelic_X_heterozygous": "HP:0001417",
    "mitochondrial": "HP:0001427",
    "monoallelic_PAR": "HP:0000006",
    "biallelic_PAR": "HP:0000007",
}
confidence_category = {
    "definitive": "GENCC:100001",
    "strong": "GENCC:100002",
    "moderate": "GENCC:100003",
    "limited": "GENCC:100004",
    "disputed": "GENCC:100005",
    "refuted": "GENCC:100006",
}
submitter_id = "GENCC:000112"
submitter_name = "G2P"
gencc_export_url = (
    "https://thegencc.org/download/action/submissions-export-xlsx?format=new"
)
SNAPSHOT_FILENAME = "G2P_disease_ids_snapshot.tsv"


def normalize_disease_id(disease_id: Optional[str]) -> str:
    """Use the same disease CURIE format for comparison and submission."""
    disease_id = (disease_id or "").strip()
    return "OMIM:" + disease_id if disease_id.isdigit() else disease_id


def normalize_snapshot_row(row: dict, line_number: int) -> dict[str, str]:
    """Validate a snapshot row and normalize its disease IDs."""
    columns = ("g2p_id", "omim_id", "mondo_id")
    if None in row or any(row.get(column) is None for column in columns):
        raise ValueError(f"Malformed snapshot row {line_number}")
    normalized = {
        "g2p_id": row["g2p_id"].strip(),
        "omim_id": normalize_disease_id(row["omim_id"]),
        "mondo_id": normalize_disease_id(row["mondo_id"]),
    }
    if not re.fullmatch(r"G2P[0-9]+", normalized["g2p_id"]):
        raise ValueError(f"Invalid G2P ID on snapshot row {line_number}")
    for column, prefix in (("omim_id", "OMIM"), ("mondo_id", "MONDO")):
        value = normalized[column]
        if value and not re.fullmatch(rf"{prefix}:[0-9]+", value):
            raise ValueError(f"Invalid {column} '{value}' on snapshot row {line_number}")
    return normalized


def read_disease_snapshot(snapshot_file: Path) -> dict[str, dict[str, str]]:
    """Read a TSV snapshot keyed by G2P ID; reject ambiguous or malformed data."""
    snapshot = {}
    with open(snapshot_file, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        columns = reader.fieldnames or []
        if not {"g2p_id", "omim_id", "mondo_id"}.issubset(columns):
            raise ValueError("Expected TSV columns: g2p_id, omim_id, mondo_id")
        if len(columns) != len(set(columns)):
            raise ValueError("Duplicate snapshot column names")
        for row in reader:
            row = normalize_snapshot_row(row, reader.line_num)
            g2p_id = row.pop("g2p_id")
            if g2p_id in snapshot:
                raise ValueError(f"Duplicate G2P ID '{g2p_id}' in snapshot")
            snapshot[g2p_id] = row
    return snapshot


def write_disease_snapshot(records: list, output_dir: Path) -> Path:
    """Save current G2P disease IDs before exceptions without overwriting a snapshot."""
    rows = []
    seen_ids = set()
    for line_number, record in enumerate(records, start=2):
        row = normalize_snapshot_row(
            {
                "g2p_id": record["g2p id"],
                "omim_id": record["disease mim"] or "",
                "mondo_id": record["disease MONDO"] or "",
            },
            line_number,
        )
        if row["g2p_id"] in seen_ids:
            raise ValueError(f"Duplicate G2P ID '{row['g2p_id']}' in current G2P data")
        seen_ids.add(row["g2p_id"])
        rows.append(row)
    output_file = output_dir / SNAPSHOT_FILENAME
    with open(output_file, mode="x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=("g2p_id", "omim_id", "mondo_id"), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda row: row["g2p_id"]))
    return output_file


def get_submission_issue(record: dict, disease_id: str) -> Optional[str]:
    """Check whether the current G2P record can be published."""
    if not disease_id:
        return "Missing disease ID"
    if record["allelic requirement"] not in allelic_requirement:
        return f"Unsupported allelic requirement '{record['allelic requirement']}'"
    if not record["hgnc id"].strip():
        return "Missing HGNC ID"
    if record["confidence"] not in confidence_category:
        return f"Unsupported confidence '{record['confidence']}'"
    try:
        datetime.fromisoformat(record["date of last review"])
    except (TypeError, ValueError):
        return f"Invalid date of last review '{record['date of last review']}'"
    return None


def fetch_g2p_records(data: dict[str, Any]) -> list:
    """
    Fetches the G2P record using download for all panels.
    User is not authenticated to ensure only visible panels are downloaded

    Args:
        data (dict[str, Any]): The DB and API configuration dictionary

    Returns:
        list: The list reader
    """
    url = f"{data['api_url'].rstrip('/')}/panel/all/download/"
    response = requests.get(url)

    if response.status_code == 200:
        csv_content = io.StringIO(response.content.decode("utf-8"))
        reader = csv.DictReader(csv_content)
        return list(reader)

    else:
        sys.exit(f"Issues downloading the G2P file from {url}")


def download_gencc_file(output_dir: Path) -> Path:
    """
    Download the latest GenCC submissions export file.

    Args:
        output_dir (Path): Directory where the downloaded file will be saved

    Returns:
        Path: Local path to the downloaded file
    """
    output_file = output_dir / "gencc-submissions.xlsx"

    try:
        response = requests.get(gencc_export_url, timeout=120)
    except requests.RequestException as exc:
        sys.exit(f"Failed to download GenCC file from {gencc_export_url}: {exc}")

    if response.status_code != 200:
        sys.exit(
            f"Failed to download GenCC file from {gencc_export_url}. "
            f"Status code: {response.status_code}"
        )

    with open(output_file, "wb") as handle:
        handle.write(response.content)

    return output_file


def write_to_the_GenCC_file(
    records_data: list,
    exceptions_dict: dict,
    outfile: Path,
    output_file_issues: Path,
) -> Path:
    """
    Write the records to be submitted to the output file 'G2P_GenCC.txt'.
    Records without disease id are excluded from the submission and written
    to file 'record_with_issues.txt'.

    Args:
        records_data (dict[str, Any]): Record of unsubmitted ids
        exceptions_dict (dict): Dictionary with the exceptions to be considered when handling the submission
        outfile (Path): Output file to write the submission into
        output_file_issues (Path): File to write the records with issues into

    Returns:
        outfile (Path): The output file with records to be submitted
    """
    with open(outfile, mode="w") as rw:
        # Write the header of the file. GenCC expects a specific format:
        # the header is expected to be at row 6; the first record is expected to be at row 13
        rw.write(
            "\n\n\n\n\nsgc_id\taction\tlocal_key\thgnc_id\thgnc_symbol\tdisease_id\tdisease_name\tmoi_id\tmoi_name"
            "\tsubmitter_id\tsubmitter_name\tclassification_id\tclassification_name\tdate"
            "\tpublic_report_url\tnotes\tpmids\tassertion_criteria_url\n\n\n\n\n\n\n"
        )
        issues_with_record = {}
        assertion_criteria_url = (
            "https://www.ebi.ac.uk/gene2phenotype/about/terminology"
        )

        for record in records_data:
            # Action 'U' (delete) should be written to the file first
            # The record object has different format from the other actions
            try:
                action = record["action"]
            except KeyError:
                action = "N"

            try:
                submission_id = record["sgc_id"]
            except KeyError:
                submission_id = ""

            if action == "U":
                line_to_output = f"{submission_id}\t{action}\n"
                rw.write(line_to_output)
                continue

            g2p_id = record["g2p id"]
            hgnc_symbol = record["gene symbol"]

            if action == "R":
                # Republish must retain the identity of the referenced SGC ID.
                hgnc_id = record["submitted_as_hgnc_id"]
                disease_id = record["submitted_as_disease_id"]
                moi_id = record["submitted_as_moi_id"]
                moi_name = (
                    record.get("submitted_as_moi_name") or record["allelic requirement"]
                )
            else:
                hgnc_id = "HGNC:" + record["hgnc id"]
                disease_id = record.get(
                    "disease id",
                    normalize_disease_id(record["disease MONDO"])
                    or normalize_disease_id(record["disease mim"]),
                )
                if exceptions_dict and g2p_id in exceptions_dict:
                    rule = exceptions_dict[g2p_id].strip()
                    if rule == "not submit":
                        issues_with_record[g2p_id] = "Excluded by exception rule"
                        continue
                    elif rule.startswith(("MONDO", "OMIM")):
                        disease_id = rule
                disease_id = normalize_disease_id(disease_id)
                moi_id = allelic_requirement.get(record["allelic requirement"])
                moi_name = record["allelic requirement"]

            issue = get_submission_issue(record, disease_id)
            if issue:
                issues_with_record[g2p_id] = issue
                continue

            disease_name = record["disease name"]

            classification_id = confidence_category[record["confidence"]]
            classification_name = record["confidence"]
            dt = datetime.fromisoformat(record["date of last review"])
            date = dt.strftime("%Y/%m/%d")
            record_url = "https://www.ebi.ac.uk/gene2phenotype/lgd/" + g2p_id
            pmids = record["publications"]

            line_to_output = f"{submission_id or ''}\t{action}\t{g2p_id}\t{hgnc_id}\t{hgnc_symbol}\t{disease_id}\t{disease_name}\t{moi_id}\t{moi_name}\t{submitter_id}\t{submitter_name}\t{classification_id}\t{classification_name}\t{date}\t{record_url}\t\t{pmids}\t{assertion_criteria_url}\n"
            rw.write(line_to_output)

    if issues_with_record:
        with open(output_file_issues, mode="a") as textfile:
            for g2p_id in issues_with_record:
                textfile.write(f"{g2p_id}\t{issues_with_record[g2p_id]}\n")

    return outfile


def create_datetime_now() -> date:
    """Creates datetime at present and formats it to YYYY-MM-DD

    Returns:
        date: Formatted date
    """

    time_now = datetime.now()
    db_date = time_now.strftime("%Y-%m-%d")
    return db_date


def convert_txt_to_excel(input_file: Path, output_file: Path):
    """Converts txt to Excel file

    Args:
        input_file (Path): Text file to be converted
        output_file (Path): Excel file that will be created
    """
    wb = Workbook()
    ws = wb.active

    delimiter = "\t"

    with open(input_file, "r") as file:
        for row_index, line in enumerate(file, start=1):
            for col_index, value in enumerate(
                line.rstrip("\n").split(delimiter), start=1
            ):
                ws.cell(row=row_index, column=col_index, value=value)
    wb.save(output_file)


def read_from_config_file(config_file: str) -> dict[str, Any]:
    """
    Reads the database and api info from the config file.

    Args:
        config_file (str): configuration file

    Returns:
        dict[str, Any]: DB/API configuration dict
    """
    data = {}
    config = ConfigParser()
    config.read(config_file)
    data["api_url"] = config["api"]["api_url"]

    return data


def prepare_output_dir(path: str) -> Path:
    """
    Create the output directory where files are going to be written.

    Args:
        path (str): path where the G2P and GenCC files are going to be saved

    Returns:
        Path: output directory
    """
    timestamp = create_datetime_now()
    base_dir = Path(path) if path else Path.cwd()
    gencc_dir = base_dir / timestamp
    gencc_dir.mkdir(parents=True, exist_ok=True)

    return gencc_dir


def handle_existing_submission(
    latest_g2p_data: list,
    exceptions_dict: dict,
    output_file: Path,
    output_file_updated: Path,
    output_file_issues: Path,
    output_file_deleted: Path,
    gencc_g2p_data: dict,
    disease_snapshot: Optional[dict[str, dict[str, str]]] = None,
) -> Tuple[Path, Path, Path]:
    """
    Method to generate the files for a new submission to GenCC.
    Some records are new, others might have been updated since last submission
    and others might have been deleted in G2P.

    Args:
        latest_g2p_data (list): Data from the G2P all records file
        exceptions_dict (dict): Dictionary with the exceptions to be considered when handling the submission
        output_file (Path): Output text file where the submission will be written into
        output_file_updated (Path): Output text file where the updated records will be written into
        output_file_issues (Path): Output text file where the records with issues will be written into
        output_file_deleted (Path): Output text file where the records that have been deleted in G2P will be written into
        gencc_g2p_data (dict): Latest GenCC data keyed by G2P ID
        disease_snapshot (dict, optional): G2P disease IDs saved for the last submission
    """
    records_to_submit = []
    records_to_update = []
    records_to_delete = []
    records_with_issues = []
    g2p_ids_live = set()
    duplicated_records = {}

    # For each G2P record determine the action:
    #  - submit (N=new)
    #  - resubmit (R=republish)
    #  - delete (U=unpublish)
    #  - no action
    for g2p_record in latest_g2p_data:
        g2p_record = g2p_record.copy()
        g2p_id = g2p_record["g2p id"]
        gencc_row = gencc_g2p_data.get(g2p_id)
        g2p_ids_live.add(g2p_id)
        g2p_mondo_id = normalize_disease_id(g2p_record["disease MONDO"])
        g2p_omim_id = normalize_disease_id(g2p_record["disease mim"])
        disease_override = None
        previous_diseases = (
            disease_snapshot.get(g2p_id) if disease_snapshot is not None else None
        )
        if gencc_row and disease_snapshot is not None and previous_diseases is None:
            records_with_issues.append(
                f"{g2p_id}\tMissing disease snapshot entry; using existing submission rules"
            )

        # Check exceptions for the record
        if g2p_id in exceptions_dict:
            rule = exceptions_dict[g2p_id].strip()
            if rule == "not submit":
                records_with_issues.append(f"{g2p_id}\texcluded by exception rule")
                if gencc_row:
                    records_to_delete.append({"sgc_id": gencc_row["sgc_id"], "action": "U"})
                continue
            elif rule.startswith("MONDO"):
                g2p_mondo_id = rule
                disease_override = g2p_mondo_id
            elif rule.startswith("OMIM"):
                g2p_omim_id = rule
                disease_override = g2p_omim_id

        old_disease_id = (
            normalize_disease_id(gencc_row["submitted_as_disease_id"])
            if gencc_row else ""
        )
        if disease_override:
            disease_id = disease_override
        elif (
            previous_diseases is not None
            and old_disease_id.startswith("OMIM:")
            and g2p_mondo_id
            and g2p_mondo_id != normalize_disease_id(previous_diseases["mondo_id"])
        ):
            # An added or changed MONDO replaces an OMIM submission, unless overridden.
            disease_id = g2p_mondo_id
        elif old_disease_id and old_disease_id in (g2p_omim_id, g2p_mondo_id):
            # Keep the submitted namespace when either G2P ID still matches.
            disease_id = old_disease_id
        else:
            disease_id = g2p_mondo_id or g2p_omim_id
        g2p_record["disease id"] = disease_id

        # Keep track of unique records: gene + genotype + disease id (Mondo id) + mechanism
        key_by_mondo = f"{g2p_record['gene symbol']}---{g2p_mondo_id}---{g2p_record['allelic requirement']}---{g2p_record['molecular mechanism']}"

        if key_by_mondo in duplicated_records and g2p_mondo_id:
            records_with_issues.append(
                f"{g2p_id}\tfound duplicated record {duplicated_records[key_by_mondo]}"
            )
        else:
            duplicated_records[key_by_mondo] = g2p_id

        issue = get_submission_issue(g2p_record, disease_id)
        if issue:
            records_with_issues.append(f"{g2p_id}\t{issue}")
            if gencc_row:
                records_to_delete.append({"sgc_id": gencc_row["sgc_id"], "action": "U"})
            continue

        # Action: submit (N=new)
        if gencc_row is None:
            g2p_record["action"] = "N"
            g2p_record["sgc_id"] = None
            records_to_submit.append(g2p_record)
        else:
            old_confidence = gencc_row["classification_title"].lower().replace(" evidence", "")
            moi_id = allelic_requirement[g2p_record["allelic requirement"]]

            if (
                disease_id != old_disease_id
                or moi_id != gencc_row["submitted_as_moi_id"]
            ):
                # Identity changes require removing the old assertion and publishing anew.
                records_to_delete.append({"sgc_id": gencc_row["sgc_id"], "action": "U"})
                g2p_record["action"] = "N"
                g2p_record["sgc_id"] = None
                records_to_submit.append(g2p_record)
            elif old_confidence != g2p_record["confidence"]:
                g2p_record["action"] = "R"
                g2p_record["sgc_id"] = gencc_row["sgc_id"]
                for field in (
                    "submitted_as_hgnc_id", "submitted_as_disease_id",
                    "submitted_as_moi_id", "submitted_as_moi_name",
                ):
                    g2p_record[field] = gencc_row[field]
                records_to_update.append(g2p_record)

    for g2p_id in gencc_g2p_data:
        # Action: delete (U=unpublish)
        if g2p_id not in g2p_ids_live:
            records_to_delete.append(
                {"sgc_id": gencc_g2p_data[g2p_id]["sgc_id"], "action": "U"}
            )

    # Write the new G2P records to submit to the GenCC file
    outfile = write_to_the_GenCC_file(
        records_to_submit, {}, output_file, output_file_issues
    )

    # Write the updated records to a separate file
    outfile_updated_records = write_to_the_GenCC_file(
        records_to_update, {}, output_file_updated, output_file_issues
    )

    outfile_deleted_records = write_to_the_GenCC_file(
        records_to_delete, {}, output_file_deleted, output_file_issues
    )

    with open(output_file_issues, mode="a") as textfile:
        for issue_info in records_with_issues:
            textfile.write(issue_info + "\n")

    return outfile, outfile_updated_records, outfile_deleted_records


def clean_disease_name(text: str) -> Optional[str]:
    """
    Remove leading '<gene>-related' from the disease name.
    Called by: build_lgd_record_summary() in LocusGenotypeDiseaseSerializer
    """
    if not text:
        return None
    text = re.sub(r"^\S+-related\s+", "", text, flags=re.IGNORECASE)
    text = re.sub(r"\(.*\)$", "", text)
    return text.strip() or None


def get_gencc_g2p_data(gencc_file):
    """
    Get all the G2P records from the GenCC file.
    These records are the reference data we use to determine records
    to submit/resubmit/delete.
    """
    gencc_g2p_data = {}

    workbook = load_workbook(gencc_file)
    sheet = workbook.active
    rows = list(sheet.iter_rows(values_only=True))
    headers = rows[0]

    gencc_data = []
    for row in rows[1:]:
        row_dict = dict(zip(headers, row))
        gencc_data.append(row_dict)

    for row in gencc_data:
        if row["submitted_as_submitter_id"] == submitter_id:
            url = row["submitted_as_public_report_url"]
            # Get the G2P ID from the URL
            g2p_id = url.replace("https://www.ebi.ac.uk/gene2phenotype/lgd/", "")

            if g2p_id.startswith("G2P"):
                if g2p_id not in gencc_g2p_data:
                    gencc_g2p_data[g2p_id] = row

    return gencc_g2p_data


def read_exceptions_file(exceptions_file: Path) -> dict:
    """
    Read the exceptions file and return a dictionary with the G2P ID as key and the rule as value.

    Args:
        exceptions_file (Path): File with the list of exceptions to be considered when handling the submission
    """
    exceptions_dict = {}

    with open(exceptions_file, mode="r") as textfile:
        for line in textfile:
            parts = line.strip().split("\t")
            # Skip header line if it exists
            if parts[0].lower() == "g2p_id":
                continue

            g2p_id, rule = parts[0], parts[1]
            exceptions_dict[g2p_id] = rule

    return exceptions_dict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "-p",
        "--path",
        help="Path where the G2P and GenCC files are going to be saved",
        required=False,
    )
    ap.add_argument("--config_file", required=True, help="G2P Configuration file")
    ap.add_argument(
        "--new_submission",
        action="store_true",
        required=False,
        help="Option to determine it is a new submission to GenCC",
    )
    ap.add_argument(
        "--gencc_file",
        required=False,
        type=Path,
        help="Latest GenCC data file (Format: xlsx). If not provided, the script will download the latest GenCC data file from the GenCC website.",
    )
    ap.add_argument(
        "--exceptions_file",
        required=False,
        type=Path,
        help="File with the list of exceptions to be considered when handling the submission",
    )
    ap.add_argument(
        "--snapshot_file",
        type=Path,
        help=(
            "Optional G2P disease-ID snapshot from the last successful submission "
            "(TSV columns: g2p_id, omim_id, mondo_id). Detects MONDO additions or "
            "changes for records submitted with OMIM."
        ),
    )
    args = ap.parse_args()

    if args.exceptions_file and not os.path.isfile(args.exceptions_file):
        ap.error(
            f"Invalid exceptions file '{args.exceptions_file}': "
            "expected an existing regular file"
        )

    disease_snapshot = None
    if args.snapshot_file:
        try:
            disease_snapshot = read_disease_snapshot(args.snapshot_file)
        except (OSError, UnicodeError, ValueError, csv.Error) as exc:
            ap.error(f"Invalid snapshot file '{args.snapshot_file}': {exc}")

    db_config = read_from_config_file(args.config_file)

    # Prepare output directory
    gencc_dir = prepare_output_dir(args.path)
    snapshot_file = gencc_dir / SNAPSHOT_FILENAME
    if snapshot_file.exists():
        ap.error(
            f"Snapshot file '{snapshot_file}' already exists. "
            "Choose a different output directory."
        )
    # File to save records that cannot be submitted due to issues
    output_file_issues = gencc_dir / "records_with_issues.txt"
    # File to save records that are going to be submitted
    output_file = gencc_dir / "G2P_GenCC.txt"
    # File to save records that are going to be submitted as updates
    output_file_updated = gencc_dir / "G2P_GenCC_updated_records.txt"
    # File to save records that have been deleted in G2P
    output_file_deleted = gencc_dir / "G2P_GenCC_deleted_records.txt"
    # File to save records that have been deleted in G2P (expected format for GenCC)
    final_output_file_deleted = gencc_dir / "G2P_GenCC_deleted_records.xlsx"
    # File to save records that are going to be submitted (expected format for GenCC)
    final_output_file = gencc_dir / "G2P_GenCC.xlsx"
    # File to save records that are going to be re-submitted (expected format for GenCC)
    final_output_file_updated = gencc_dir / "G2P_GenCC_updated_records.xlsx"

    gencc_file = args.gencc_file

    print("Getting G2P records from the API...")
    g2p_data = fetch_g2p_records(db_config)
    print("Getting G2P records from the API... done")

    exceptions_dict = {}
    if args.exceptions_file:
        print(f"\nGetting exceptions from file {args.exceptions_file}...")
        exceptions_dict = read_exceptions_file(args.exceptions_file)
        print(f"Getting exceptions from file {args.exceptions_file}... done")

    if args.new_submission:
        print("\nHandling new submission...")
        # A new submission means that all records are going to be submitted
        # for the first time
        outfile = write_to_the_GenCC_file(
            g2p_data, exceptions_dict, output_file, output_file_issues
        )
        print("Handling new submission... done")
    else:
        if gencc_file:
            if not os.path.isfile(gencc_file):
                sys.exit(f"Invalid file '{gencc_file}'")
        else:
            print(f"\nDownloading GenCC data from {gencc_export_url}...")
            gencc_file = download_gencc_file(gencc_dir)
            print(f"Downloading GenCC data from {gencc_export_url}... done")

        print("\nHandling existing submission...")
        print(f"Getting G2P data from GenCC file {gencc_file}")
        gencc_g2p_data = get_gencc_g2p_data(gencc_file)

        outfile, outfile_updated_records, outfile_deleted_records = (
            handle_existing_submission(
                g2p_data,
                exceptions_dict,
                output_file,
                output_file_updated,
                output_file_issues,
                output_file_deleted,
                gencc_g2p_data,
                disease_snapshot,
            )
        )

    print("\nConverting text file to Excel file...")
    convert_txt_to_excel(outfile, final_output_file)
    if not args.new_submission:
        convert_txt_to_excel(outfile_updated_records, final_output_file_updated)
        convert_txt_to_excel(outfile_deleted_records, final_output_file_deleted)
    print("Converting text file to Excel file... done")

    try:
        snapshot_file = write_disease_snapshot(g2p_data, gencc_dir)
    except (OSError, ValueError) as exc:
        sys.exit(f"Failed to write G2P disease-ID snapshot: {exc}")
    print(f"\nG2P disease-ID snapshot saved to {snapshot_file}")


if __name__ == "__main__":
    main()
