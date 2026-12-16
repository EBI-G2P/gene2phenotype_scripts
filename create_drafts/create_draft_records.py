#!/usr/bin/env python3

import sys
import argparse
import configparser
import csv
import io
from pathlib import Path
import os.path
import re
import requests
import json


"""
Script to create automatic draft records in G2P.

For ClinGen, the input file must be the JSON output from
gemini_analise_clingen.py. Records from fetch_clingen.py are not sufficient
because they do not contain the Gemini-extracted publications, mechanism,
allelic requirement, phenotypes, and mechanism evidence required for draft
creation.

Supported sources:
- clingen creates drafts from Gemini-enriched ClinGen JSON.
- immune creates drafts from an immunology workbook plus Gemini-enriched ClinGen JSON.
- g2p_internal creates one draft per association CSV in an input folder.

Options:
        --source             clingen, immune or g2p_internal
        --input_file         ClinGen JSON for clingen or immune
        --input_dir          Folder of association CSVs for g2p_internal
        --config             Config file with G2P API details
        --panel              G2P panel name e.g. "Ear disorders"
        --clingen_panel      Optional ClinGen panel filter when --source is clingen
        --immune_file        Immunology workbook when --source is immune
        --genes_to_include   Optional gene-symbol allowlist, one gene per line
        --output_file        Optional JSON output file; if set, drafts are not inserted into the API

Example ClinGen usage:
    python create_draft_records.py \
        --config config.ini \
        --source clingen \
        --panel "Ear disorders" \
        --clingen_panel "Hearing Loss Gene Curation Expert Panel" \
        --input_file clingen_extracted_data_2026-09-25_gemini.json

Example Immune usage:
    python create_draft_records.py \
        --config config.ini \
        --source immune \
        --panel "Immunological disorders" \
        --input_file clingen_extracted_data_2026-09-25_gemini.json \
        --immune_file immune_panel.xlsx

Example g2p_internal usage:
    python create_draft_records.py \
        --config config.ini \
        --source g2p_internal \
        --panel "Cardiac disorders" \
        --input_dir association_csvs
"""

valid_mechanisms = [
    "loss of function",
    "gain of function",
    "dominant negative",
    "undetermined non loss of function",
    "undetermined",
]

allelic_requirement_mapping = {
    "autosomal recessive": "biallelic_autosomal",
    "biallelic": "biallelic_autosomal",
    "autosomal dominant": "monoallelic_autosomal",
    "X-linked": "monoallelic_X",
}

MAX_SESSION_NAME_LENGTH = 100
REQUIRED_G2P_INTERNAL_COLUMNS = {"pmid", "gene_text", "disease_text"}
G2P_INTERNAL_VARIANT_FIELDS = (
    "variant_text",
    "observed_genotype_text",
    "variant_origin_text",
    "variant_consequence_text",
)
REQUIRED_GEMINI_CLINGEN_FIELDS = {
    "pmids",
    "disease_id",
    "mechanism",
    "allelic_requirement",
    "phenotypes",
    "evidence",
    "comment",
}


def build_session_name(*parts: str) -> str:
    """Build a DB-safe session name within the column length limit."""
    return "_".join(parts)[:MAX_SESSION_NAME_LENGTH]


def normalize_excel_headers(headers: tuple) -> list[str]:
    """Make worksheet headers usable as unique dictionary keys."""
    counts = {}
    normalized_headers = []

    for index, header in enumerate(headers, start=1):
        header_text = str(header).strip() if header is not None else f"column_{index}"
        if not header_text:
            header_text = f"column_{index}"

        counts[header_text] = counts.get(header_text, 0) + 1
        if counts[header_text] > 1:
            header_text = f"{header_text}_{counts[header_text]}"

        normalized_headers.append(header_text)

    return normalized_headers


def login(
    api_username: str, api_password: str, api_url: str
) -> requests.cookies.RequestsCookieJar:
    """Login into G2P API"""
    login_url = f"{api_url.rstrip('/')}/login/"

    response = requests.post(
        login_url, json={"username": api_username, "password": api_password}
    )

    if response.status_code != 200:
        sys.exit("Login failed. Check your credentials and API URL.")

    return response.cookies


def logout(api_url: str, cookies: requests.cookies.RequestsCookieJar) -> None:
    """Logout of the API"""
    logout_url = f"{api_url.rstrip('/')}/logout/"

    response = requests.post(logout_url, cookies=cookies)

    if response.status_code != 204:
        sys.exit("Logout failed. Check your credentials and API URL.")


def download_g2p_records(
    api_url: str, cookies: requests.cookies.RequestsCookieJar
) -> list:
    url = f"{api_url.rstrip('/')}/panel/all/download/"

    try:
        response = requests.get(url, cookies=cookies)
    except Exception as error:
        sys.exit(f"Failed to download G2P file: {error}")

    if response.status_code != 200:
        sys.exit(f"Failed to download G2P file. Status code: {response.status_code}")

    csv_content = io.StringIO(response.content.decode("utf-8"))
    reader = csv.DictReader(csv_content)
    return list(reader)


def process_g2p_records(g2p_records: list) -> dict:
    """Index G2P records by gene symbol for ClinGen duplicate checks."""
    g2p_data_by_gene = {}

    for record in g2p_records:
        gene_symbol = record["gene symbol"]
        g2p_data_by_gene.setdefault(gene_symbol, []).append(
            {
                "g2p_id": record["g2p id"],
                "disease": record["disease name"],
                "mondo_id": record["disease MONDO"],
                "omim_id": record["disease mim"],
                "panel": record["panel"],
            }
        )

    return g2p_data_by_gene


def get_all_automatic_drafts(
    api_url: str, cookies: requests.cookies.RequestsCookieJar
) -> dict:
    """Fetch all automatic draft records from G2P"""
    drafts = {}

    url = f"{api_url.rstrip('/')}/curations/?scope=all&type=automatic"
    response = requests.get(url, cookies=cookies)
    if response.status_code != 200:
        sys.exit(f"Failed to fetch draft records: {response.text}")
    else:
        data_response = response.json()["results"]
        for draft in data_response:
            drafts[draft["session_name"]] = draft

    return drafts


def insert_draft_record(
    api_url: str, cookies: requests.cookies.RequestsCookieJar, draft_data: dict
) -> None:
    """
    Insert a draft record into G2P
    The endpoint accepts the following data format:
        {
            "json_data": {...},
            "status": "automatic"  # optional, default is 'manual'
        }
    """
    url = f"{api_url.rstrip('/')}/add/curation/"
    response = requests.post(url, json=draft_data, cookies=cookies)
    if response.status_code != 200:
        sys.exit(f"Failed to insert draft record: {response.text}")
    else:
        print(f"Draft record inserted successfully: {response.json()}")


def handle_draft_record(
    final_draft: dict,
    api_url: str,
    cookies: requests.cookies.RequestsCookieJar,
    output_records: list | None,
) -> None:
    draft_data = {"json_data": final_draft, "status": "automatic"}
    if output_records is not None:
        output_records.append(draft_data)
    else:
        insert_draft_record(api_url, cookies, draft_data)


def write_draft_output(output_file: str, output_records: list) -> None:
    with open(output_file, "wt", encoding="utf-8") as fh:
        json.dump(output_records, fh, indent=2)


def fetch_pmid_info(api_url: str, pmid: str) -> dict:
    url = f"{api_url.rstrip('/')}/publication/{pmid}"
    response = requests.get(url)
    if response.status_code != 200:
        sys.exit(f"Cannot fetch PMID {pmid}")
    else:
        return response.json()["results"][0]


def fetch_disease_info(api_url: str, disease_id: str) -> dict:
    url = f"{api_url.rstrip('/')}/external_disease/{disease_id}"
    response = requests.get(url)
    if response.status_code != 200:
        sys.exit(f"Cannot fetch disease {disease_id}")
    else:
        return response.json()["results"][0]


def normalize_disease_name_for_comparison(disease_name: str) -> str:
    """Normalize disease names before comparing G2P and ClinGen records."""
    disease_name = re.sub(".*\\-related ", "", disease_name)
    disease_name = disease_name.replace(",", "")
    disease_name = re.sub(r"\s+type\s+\d+[A-Za-z]*\b", "", disease_name)
    disease_name = re.sub(r"\s+\d+[A-Za-z]+\W*$", "", disease_name)
    disease_name = re.sub(r"\s+dominant\W*$", "", disease_name, flags=re.IGNORECASE)
    disease_name = re.sub(r"\s+", " ", disease_name)
    return disease_name.strip().lower()


def disease_word_order_key(disease_name: str) -> str:
    """Return a comparison key that ignores word order."""
    words = re.findall(r"[a-z0-9]+", disease_name)
    return " ".join(sorted(words))


def disease_matches_g2p(g2p_disease: str, source_disease: str) -> bool:
    normalized_g2p_disease = normalize_disease_name_for_comparison(g2p_disease)
    normalized_source_disease = normalize_disease_name_for_comparison(source_disease)

    return (
        normalized_g2p_disease == normalized_source_disease
        or disease_word_order_key(normalized_g2p_disease)
        == disease_word_order_key(normalized_source_disease)
    )


def read_genes_to_include(genes_to_include: str) -> list:
    """Read file with list of genes to include in draft records."""
    if not os.path.isfile(genes_to_include):
        sys.exit(f"Invalid file with genes to include '{genes_to_include}'")

    with open(genes_to_include, "r", encoding="utf-8") as fh:
        return [line.strip() for line in fh if line.strip()]


def format_mechanism_evidence(record: dict) -> list:
    formatted_evidence = []
    for mechanism_evidence in record.get("evidence", []):
        if isinstance(mechanism_evidence, dict):
            mechanism_evidence_type = mechanism_evidence.get(
                "type", ""
            ) or mechanism_evidence.get("evidence_type", "")
            if "description" in mechanism_evidence:
                formatted_evidence.append(
                    f"{mechanism_evidence_type}: {mechanism_evidence['description']}"
                )
            elif "evidence" in mechanism_evidence:
                formatted_evidence.append(
                    f"{mechanism_evidence_type}: {mechanism_evidence['evidence']}"
                )
            else:
                formatted_evidence.append(mechanism_evidence_type)
        else:
            formatted_evidence.append(str(mechanism_evidence))

    return formatted_evidence


def build_clingen_mechanism_evidence(record: dict) -> str:
    evidence_parts = []
    mechanism_evidence = format_mechanism_evidence(record)

    if mechanism_evidence:
        evidence_parts.append("Summary: " + "; ".join(mechanism_evidence))

    for exp_evidence in record.get("experimental_evidence", []):
        pmid_match = re.search(r"PMID:\s*(\d+)", exp_evidence.get("reference", ""))
        pmid = pmid_match.group(1) if pmid_match else None
        if not pmid:
            continue

        evidence_parts.append(
            f"Experimental evidence for PMID {pmid}: "
            f"{exp_evidence.get('experimental_category', '')}; "
            f"Explanation: {exp_evidence.get('explanation', '')}"
        )

    return "\n\n".join(evidence_parts)


def validate_gemini_clingen_record(record: dict) -> None:
    missing_fields = REQUIRED_GEMINI_CLINGEN_FIELDS - set(record)
    if missing_fields:
        missing_fields_list = ", ".join(sorted(missing_fields))
        gene_symbol = record.get("gene_symbol", "unknown gene")
        sys.exit(
            "ERROR: ClinGen input must be generated by gemini_analise_clingen.py. "
            f"Record for {gene_symbol} is missing fields: {missing_fields_list}"
        )


def validate_clingen_panel(records: list, clingen_panel: str) -> None:
    if not clingen_panel:
        return

    available_panels = sorted(
        {
            record.get("clingen_panel", "")
            for record in records
            if record.get("clingen_panel")
        }
    )
    if clingen_panel not in available_panels:
        available_panel_text = "\n".join(f"- {panel}" for panel in available_panels)
        sys.exit(
            f"ERROR: ClinGen panel '{clingen_panel}' was not found in input.\n"
            f"Available panels:\n{available_panel_text}"
        )


def matching_g2p_records(record: dict, g2p_data_by_gene: dict) -> list:
    matched_records = []
    gene = record["gene_symbol"]
    record_mondo_id = record.get("mondo_id", "")

    for g2p_record in g2p_data_by_gene.get(gene, []):
        g2p_mondo_id = g2p_record.get("mondo_id", "")
        if (record_mondo_id and g2p_mondo_id and g2p_mondo_id == record_mondo_id) or (
            disease_matches_g2p(g2p_record["disease"], record["disease"])
        ):
            matched_records.append(g2p_record)

    return matched_records


def build_existing_g2p_comment(g2p_records: list) -> str:
    existing_records = []
    for record in g2p_records:
        existing_records.append(
            f"{record['g2p_id']} | {record['panel']} | {record['disease']}"
        )
    return "Existing G2P records for this gene: " + "; ".join(existing_records) + "\n"


def build_disease_cross_references(record: dict, api_url: str) -> list:
    disease_cross_references = []

    if record.get("mondo_id"):
        disease_data = fetch_disease_info(api_url, record["mondo_id"])
        disease_cross_references.append(
            {
                "source": "Mondo",
                "identifier": record["mondo_id"],
                "disease_name": disease_data["disease"].lower(),
                "original_disease_name": disease_data["disease"],
            }
        )

    disease_ids = record.get("disease_id", [])
    if isinstance(disease_ids, str):
        disease_ids = disease_ids.split(",")

    for disease_id in disease_ids:
        disease_id = str(disease_id).strip()
        if not disease_id:
            continue

        if disease_id.startswith("OMIM:") or disease_id.startswith("MIM:"):
            disease_id = disease_id.replace("OMIM:", "").replace("MIM:", "").strip()
            if not disease_id.isdigit():
                continue
            disease_data = fetch_disease_info(api_url, disease_id)
            disease_cross_references.append(
                {
                    "source": "OMIM",
                    "identifier": disease_id,
                    "disease_name": disease_data["disease"].lower(),
                    "original_disease_name": disease_data["disease"],
                }
            )
        elif disease_id.startswith("MONDO:"):
            disease_data = fetch_disease_info(api_url, disease_id)
            disease_cross_references.append(
                {
                    "source": "Mondo",
                    "identifier": disease_id,
                    "disease_name": disease_data["disease"].lower(),
                    "original_disease_name": disease_data["disease"],
                }
            )

    return disease_cross_references


def prepare_clingen_draft_records(
    input_file: str,
    panel_name: str,
    source: str,
    automatic_drafts: dict,
    api_url: str,
    cookies: requests.cookies.RequestsCookieJar,
    clingen_panel: str,
    genes_to_include: str,
    output_records: list | None = None,
) -> None:
    with open(input_file) as fh:
        data = json.load(fh)

    validate_clingen_panel(data, clingen_panel)
    for record in data:
        if not clingen_panel or record.get("clingen_panel") == clingen_panel:
            validate_gemini_clingen_record(record)

    g2p_records = download_g2p_records(api_url, cookies)
    g2p_data_by_gene = process_g2p_records(g2p_records)
    genes_to_keep = read_genes_to_include(genes_to_include) if genes_to_include else []
    genes_found = []
    total_records = 0
    new_records = 0
    records_to_check = 0
    skipped_existing_records = 0

    for record in data:
        if clingen_panel and record.get("clingen_panel") != clingen_panel:
            continue

        total_records += 1
        gene = record["gene_symbol"]

        if genes_to_keep and gene not in genes_to_keep:
            continue

        genes_found.append(gene)
        matched_g2p_records = matching_g2p_records(record, g2p_data_by_gene)
        if matched_g2p_records:
            skipped_existing_records += 1
            continue

        existing_gene_records = g2p_data_by_gene.get(gene, [])
        if existing_gene_records:
            records_to_check += 1
        else:
            new_records += 1

        final_draft = {}
        final_draft["extra_comment"] = ""
        if existing_gene_records:
            final_draft["extra_comment"] += build_existing_g2p_comment(
                existing_gene_records
            )
        if record.get("comment"):
            final_draft["extra_comment"] += f"Gemini comment: {record['comment']}\n"

        final_draft["locus"] = gene
        final_draft["panels"] = [panel_name]
        final_draft["public_comment"] = ""
        final_draft["private_comment"] = ""
        final_draft["cross_cutting_modifier"] = []
        final_draft["variant_types"] = []
        final_draft["variant_descriptions"] = []
        final_draft["variant_consequences"] = []

        final_draft["source_data"] = {"name": source}
        if "url" in record:
            final_draft["source_data"]["url"] = record["url"]

        final_draft["confidence"] = ""
        if record.get("confidence"):
            final_draft["source_data"]["confidence"] = record["confidence"].lower()

        final_draft["publications"] = []
        for pmid in record["pmids"]:
            publication_data = fetch_pmid_info(api_url, pmid)
            final_draft["publications"].append(
                {
                    "pmid": pmid,
                    "year": publication_data["year"],
                    "title": publication_data["title"],
                    "source": publication_data["source"],
                    "authors": publication_data["authors"],
                    "comment": "",
                    "families": None,
                    "ancestries": "",
                    "consanguineous": "unknown",
                    "affectedIndividuals": None,
                }
            )

        final_draft["phenotypes"] = []
        if record["phenotypes"]:
            final_draft["source_data"]["phenotypes"] = record["phenotypes"]

        final_draft["allelic_requirement"] = ""
        if record["allelic_requirement"] in allelic_requirement_mapping:
            final_draft["allelic_requirement"] = allelic_requirement_mapping[
                record["allelic_requirement"]
            ]
        else:
            final_draft["extra_comment"] += (
                "Unsupported allelic requirement: "
                + record["allelic_requirement"]
                + "\n"
            )

        final_draft["source_data"]["mechanism_comment"] = ""
        valid_mechanism = ""
        if (
            record.get("mechanism")
            and record["mechanism"].lower().replace("-", " ") not in valid_mechanisms
        ):
            final_draft["source_data"]["mechanism_comment"] += (
                "Unsupported mechanism: " + record["mechanism"]
            )
        elif record.get("mechanism"):
            valid_mechanism = record["mechanism"].lower().replace("-", " ")

        final_draft["molecular_mechanism"] = {
            "name": "",
            "support": "",
        }
        final_draft["mechanism_synopsis"] = []
        final_draft["mechanism_evidence"] = []
        final_draft["source_data"]["mechanism"] = valid_mechanism

        mechanism_evidence = build_clingen_mechanism_evidence(record)
        if mechanism_evidence:
            final_draft["source_data"]["mechanism_evidence"] = mechanism_evidence

        final_draft["disease"] = {
            "disease_name": "",
            "cross_references": [],
        }
        final_draft["source_data"]["disease"] = record["disease"]
        final_draft["source_data"]["disease_cross_references"] = (
            build_disease_cross_references(record, api_url)
        )

        final_draft["session_name"] = build_session_name(
            gene,
            final_draft["allelic_requirement"],
            record["disease"],
        )

        if final_draft["session_name"] in automatic_drafts:
            print(
                f"Draft record for session '{final_draft['session_name']}' already exists. Skipping insertion."
            )
            continue

        handle_draft_record(
            final_draft,
            api_url,
            cookies,
            output_records,
        )

    print(f"\nTotal ClinGen records in panel: {total_records}")
    print(f"New records: {new_records}")
    print(f"Potential new records: {records_to_check}")
    print(f"Existing records skipped: {skipped_existing_records}")

    if genes_to_keep:
        genes_not_found = set(genes_to_keep) - set(genes_found)
        if genes_not_found:
            print(
                "\nThe following genes were not found in the ClinGen data but are "
                f"in the list of genes to keep:\n{', '.join(sorted(genes_not_found))}"
            )


def read_g2p_internal_json_array(record: dict, column: str, item_type: type) -> list:
    """Decode an optional extraction column, validating its array elements."""
    raw = record.get(column, "")
    try:
        values = json.loads(raw) if raw.strip() else []
    except json.JSONDecodeError as error:
        raise ValueError(f"invalid {column}: {error}") from error
    if not isinstance(values, list) or any(
        not isinstance(value, item_type) for value in values
    ):
        expected = "objects" if item_type is dict else "strings"
        raise ValueError(f"{column} must be a JSON array of {expected}")
    return values


def read_g2p_internal_inputs(input_dir: str, genes_to_include: str | None = None) -> list:
    """Validate all input CSVs before any drafts are inserted."""
    directory = Path(input_dir)
    if not directory.is_dir():
        raise ValueError(f"Invalid g2p_internal input directory '{input_dir}'")
    input_files = sorted(
        path for path in directory.iterdir()
        if path.is_file() and path.suffix.lower() == ".csv"
    )
    if not input_files:
        raise ValueError(f"No CSV files found in '{input_dir}'")
    genes_to_keep = (
        {gene.casefold() for gene in read_genes_to_include(genes_to_include)}
        if genes_to_include else None
    )
    inputs = []
    for input_file in input_files:
        records = []
        with input_file.open(encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh)
            headers = reader.fieldnames or []
            missing = REQUIRED_G2P_INTERNAL_COLUMNS - set(headers)
            if missing:
                raise ValueError(
                    f"{input_file.name}: missing mandatory columns: "
                    + ", ".join(sorted(missing))
                )
            if len(headers) != len(set(headers)):
                raise ValueError(f"{input_file.name}: duplicate column names")
            for row_number, record in enumerate(reader, start=2):
                try:
                    if None in record or any(value is None for value in record.values()):
                        raise ValueError("row does not match the CSV header")
                    for column in REQUIRED_G2P_INTERNAL_COLUMNS:
                        record[column] = record[column].strip()
                    if not re.fullmatch(r"[0-9]+", record["pmid"]):
                        raise ValueError("pmid must contain digits only")
                    if not record["gene_text"]:
                        raise ValueError("gene_text must not be empty")
                    record["phenotypes"] = read_g2p_internal_json_array(
                        record, "phenotype_texts_json", str
                    )
                    record["variant_observations"] = read_g2p_internal_json_array(
                        record, "variant_observations_json", dict
                    )
                    for observation in record["variant_observations"]:
                        if any(
                            observation.get(field) is not None
                            and not isinstance(observation[field], str)
                            for field in G2P_INTERNAL_VARIANT_FIELDS
                        ):
                            raise ValueError("variant text fields must be strings or null")
                except ValueError as error:
                    raise ValueError(
                        f"{input_file.name}, row {row_number}: {error}"
                    ) from error
                records.append(record)
        if not records:
            raise ValueError(f"{input_file.name}: no association rows")
        genes = {record["gene_text"].casefold() for record in records}
        if len(genes) != 1:
            raise ValueError(
                f"{input_file.name}: expected one gene per file; found "
                + ", ".join(sorted({record["gene_text"] for record in records}))
            )
        if not any(record["disease_text"] for record in records):
            raise ValueError(f"{input_file.name}: disease_text must not be empty in every row")
        if genes_to_keep is None or genes & genes_to_keep:
            inputs.append((input_file, records))
    return inputs


def build_g2p_internal_session_name(gene: str, number: int, source: str) -> str:
    """Name a gene's numbered draft using the current source label."""
    session_name = f"{gene}_draft{number}_{source}"
    if len(session_name) > MAX_SESSION_NAME_LENGTH:
        raise ValueError(f"Session name exceeds {MAX_SESSION_NAME_LENGTH} characters: {session_name}")
    return session_name


def format_g2p_internal_publication_comment(record: dict) -> str:
    classification = record.get("screening_classification", "").strip()
    publication_type = (
        "This publication is not reporting cases"
        if classification.casefold() in {"other", "uncertain"}
        else classification or "not reported"
    )
    lines = [f"type: {publication_type}", ""]
    for field in (
        "disease_text", "genetic_disease_context_text", "original_contribution_text",
        "allelic_requirement_text", "inheritance_mode_text", "number_of_individuals_text",
    ):
        lines.append(f"{field.removesuffix('_text')}: {record.get(field) or 'not reported'}")
        if field in {"genetic_disease_context_text", "original_contribution_text"}:
            lines.append("")
    return "\n".join(lines)


def merge_g2p_internal_publication_comments(records: list) -> str:
    """Merge diseases only when the remaining displayed source fields match."""
    groups = {}
    for record in records:
        # Use the formatter so grouping follows the fields and defaults shown
        # to curators, while excluding the disease from the comparison.
        shared_comment = format_g2p_internal_publication_comment(
            {**record, "disease_text": ""}
        )
        groups.setdefault(shared_comment, []).append(record)
    comments = []
    for group in groups.values():
        diseases = dict.fromkeys(
            record["disease_text"] for record in group if record["disease_text"]
        )
        comments.append(format_g2p_internal_publication_comment(
            {**group[0], "disease_text": "; ".join(diseases)}
        ))
    return "\n\n".join(comments)


def build_g2p_internal_draft(
    records: list,
    panel_name: str,
    source: str,
    metadata: dict,
    session_number: int = 1,
) -> dict:
    """Merge a single gene's associations, keeping extracted text for review."""
    gene = records[0]["gene_text"]
    diseases = list(dict.fromkeys(
        record["disease_text"] for record in records if record["disease_text"]
    ))
    final_draft = {
        "session_name": build_g2p_internal_session_name(gene, session_number, source),
        "locus": gene,
        "panels": [panel_name],
        "disease": {"disease_name": "", "cross_references": []},
        "confidence": "",
        "phenotypes": [],
        "source_data": {
            "name": source,
            "disease": "; ".join(diseases),
            "phenotypes": [],
            "variant_information": "",
            "publications": {},
            "mechanism": "",
            "mechanism_comment": "",
            "mechanism_evidence": "",
        },
        "publications": [],
        "allelic_requirement": "",
        "cross_cutting_modifier": [],
        "variant_types": [],
        "variant_descriptions": [],
        "variant_consequences": [],
        "molecular_mechanism": {"name": "", "support": ""},
        "mechanism_synopsis": [],
        "mechanism_evidence": [],
        "public_comment": "",
        "private_comment": "",
    }
    records_by_pmid = {}
    for record in records:
        records_by_pmid.setdefault(record["pmid"], []).append(record)
    variant_sections = []
    for pmid, publication_records in records_by_pmid.items():
        publication_data = metadata[pmid]
        final_draft["publications"].append({
            "pmid": pmid,
            **{field: publication_data[field] for field in ("year", "title", "source", "authors")},
            "comment": "",
            "families": None,
            "ancestries": "",
            "consanguineous": "unknown",
            "affectedIndividuals": None,
        })
        source_data = final_draft["source_data"]
        source_data["publications"][pmid] = merge_g2p_internal_publication_comments(
            publication_records
        )
        phenotypes = list(dict.fromkeys(
            phenotype for record in publication_records for phenotype in record["phenotypes"]
        ))
        if phenotypes:
            source_data["phenotypes"].append(f"PMID {pmid}: {'; '.join(phenotypes)}")
        observations = []
        for record in publication_records:
            for observation in record["variant_observations"]:
                variant = {
                    field.removesuffix("_text"): observation.get(field)
                    for field in G2P_INTERNAL_VARIANT_FIELDS
                }
                if variant not in observations:
                    observations.append(variant)
        if observations:
            variant_sections.append(
                f"PMID {pmid}\n" + json.dumps(observations, ensure_ascii=False, indent=2)
            )
    final_draft["source_data"]["variant_information"] = "\n\n".join(variant_sections)
    mechanisms = []
    mechanism_comments = []
    mechanism_evidence = []
    for record in records:
        pmid = record["pmid"]
        mechanism = record.get("molecular_mechanism_text", "")
        evidence_type = record.get("mechanism_evidence_type", "")
        if mechanism.strip() or evidence_type.strip():
            mechanism_comments.append(f"PMID {pmid}\nOriginal disease: {record['disease_text']}")
            if mechanism.strip():
                mechanisms.append(f"PMID {pmid}: {mechanism}")
            if evidence_type.strip():
                mechanism_evidence.append(f"PMID {pmid}: {evidence_type}")
    for field, values in (
        ("mechanism", mechanisms), ("mechanism_comment", mechanism_comments),
        ("mechanism_evidence", mechanism_evidence),
    ):
        final_draft["source_data"][field] = "\n\n".join(dict.fromkeys(values))
    return final_draft


def prepare_g2p_internal_draft_records(
    inputs: list,
    panel_name: str,
    source: str,
    automatic_drafts: dict,
    api_url: str,
    cookies: requests.cookies.RequestsCookieJar,
    output_records: list | None = None,
) -> None:
    metadata = {}
    existing_sessions = set(automatic_drafts)
    gene_counts = {}
    processed_inputs = set()
    for input_file, records in inputs:
        if input_file in processed_inputs:
            continue
        processed_inputs.add(input_file)
        gene = records[0]["gene_text"]
        gene_key = gene.casefold()
        gene_counts[gene_key] = gene_counts.get(gene_key, 0) + 1
        session_number = gene_counts[gene_key]
        session_name = build_g2p_internal_session_name(gene, session_number, source)
        if session_name in existing_sessions:
            print(f"Draft record for session '{session_name}' already exists. Skipping.")
            continue
        for pmid in dict.fromkeys(record["pmid"] for record in records):
            if pmid not in metadata:
                metadata[pmid] = fetch_pmid_info(api_url, pmid)
        final_draft = build_g2p_internal_draft(records, panel_name, source, metadata, session_number)
        handle_draft_record(final_draft, api_url, cookies, output_records)
        existing_sessions.add(session_name)
        print(f"Prepared draft for {final_draft['locus']} from {input_file.name}")


def prepare_draft_records_immuno(
    input_file: str,
    immune_file: str,
    panel_name: str,
    source: str,
    automatic_drafts: dict,
    api_url: str,
    cookies: requests.cookies.RequestsCookieJar,
    output_records: list | None = None,
) -> None:
    """
    Read the input file from the immune panel to build the draft records.
    It also attaches ClinGen data to the draft record if the gene is present in
    the ClinGen input file.
    """
    import openpyxl

    ar_mapping = {
        "AR": "biallelic_autosomal",
        "AD": "monoallelic_autosomal",
        "XL": "monoallelic_X",
    }

    mechanism_mapping = {
        "GOF": "gain of function",
        "LOF": "loss of function",
        "DN": "dominant negative",
    }

    if not os.path.isfile(immune_file):
        sys.exit(f"Invalid immune file '{immune_file}'")

    workbook = openpyxl.load_workbook(immune_file, read_only=True, data_only=True)
    worksheet = workbook[workbook.sheetnames[0]]

    rows = worksheet.iter_rows(values_only=True)
    try:
        raw_headers = next(rows)
    except StopIteration:
        sys.exit(f"Immune file '{immune_file}' is empty")

    headers = normalize_excel_headers(raw_headers)
    immuno_records = []

    for row in rows:
        if row is None or not any(
            value is not None and str(value).strip() != "" for value in row
        ):
            continue

        record = {}
        for index, header in enumerate(headers):
            value = row[index] if index < len(row) else None
            if isinstance(value, str):
                value = value.strip()
            record[header] = value

        # print("\n\n->", record)

        if "G2P record" in record and record["G2P record"] is not None:
            print(
                f"Gene is already in G2P: {record['Genetic defect']}. Skipping draft creation."
            )
            continue

        disease_name = record["Disease"].strip()
        gene_symbol = record["Genetic defect"].strip()

        if record["Inheritance"] is None:
            allelic_requirement = ""
        else:
            allelic_requirement = ar_mapping.get(record["Inheritance"].strip(), "")

        if record["GOF/DN"] is None:
            mechanism = ""
        else:
            mechanism = mechanism_mapping.get(record["GOF/DN"].strip(), "")

        # Check if mechanism is in disease name
        if mechanism == "":
            if "(LOF)" in disease_name or " LOF" in disease_name:
                mechanism = "loss of function"
            elif "(GOF)" in disease_name or " GOF" in disease_name:
                mechanism = "gain of function"
            elif "(DN)" in disease_name or " DN" in disease_name:
                mechanism = "dominant negative"

        # Attach data to record
        record["allelic_requirement"] = allelic_requirement
        record["mechanism"] = mechanism
        record["gene_symbol"] = gene_symbol
        record["disease_name"] = disease_name

        # print("---> Gene:", gene_symbol, "Disease:", disease_name, "AR:", allelic_requirement, "Mechanism:", mechanism)

        immuno_records.append(record)

    workbook.close()

    pre_draft_dict = {}
    with open(input_file) as fh:
        pre_draft_data = json.load(fh)
        for record in pre_draft_data:
            if record["gene_symbol"] not in pre_draft_dict:
                pre_draft_dict[record["gene_symbol"]] = [record]
            else:
                pre_draft_dict[record["gene_symbol"]].append(record)

    count_gene_symbols = {}

    for immuno_record in immuno_records:
        if immuno_record["gene_symbol"] not in pre_draft_dict:
            continue

        if immuno_record["gene_symbol"] in count_gene_symbols:
            count_gene_symbols[immuno_record["gene_symbol"]] += 1
        else:
            count_gene_symbols[immuno_record["gene_symbol"]] = 1

        disease_name = immuno_record["disease_name"]
        mechanism = immuno_record["mechanism"]
        pre_drafts_clingen = pre_draft_dict[immuno_record["gene_symbol"]]
        clingen_record = None

        if len(pre_drafts_clingen) > 1:
            for pre_draft in pre_drafts_clingen:
                ar = allelic_requirement_mapping.get(
                    pre_draft["allelic_requirement"], ""
                )
                if ar == immuno_record["allelic_requirement"] and (
                    pre_draft["mechanism"] == mechanism
                    or pre_draft["mechanism"] == ""
                    or mechanism == ""
                ):
                    clingen_record = pre_draft
                    break
        else:
            if count_gene_symbols[immuno_record["gene_symbol"]] > 1:
                print(
                    f"WARNING: Multiple immune rows for gene: {immuno_record['gene_symbol']}"
                )

            ar = allelic_requirement_mapping.get(
                pre_drafts_clingen[0]["allelic_requirement"], ""
            )
            if ar == immuno_record["allelic_requirement"] and (
                pre_drafts_clingen[0]["mechanism"] == mechanism
                or pre_drafts_clingen[0]["mechanism"] == ""
                or mechanism == ""
            ):
                clingen_record = pre_drafts_clingen[0]
            else:
                print(
                    f"WARNING: No matching allelic requirement/mechanism for gene: {immuno_record['gene_symbol']}. Skipping."
                )
                continue

        final_draft = {}
        final_draft["locus"] = immuno_record["gene_symbol"]
        final_draft["panels"] = [panel_name]
        final_draft["public_comment"] = ""
        final_draft["private_comment"] = ""
        final_draft["cross_cutting_modifier"] = []
        final_draft["variant_types"] = []
        final_draft["variant_descriptions"] = []
        final_draft["variant_consequences"] = []
        final_draft["confidence"] = ""
        final_draft["phenotypes"] = []
        final_draft["allelic_requirement"] = immuno_record["allelic_requirement"]

        if clingen_record is None:
            print(
                f"WARNING: No matching ClinGen record found for gene: {immuno_record['gene_symbol']}, allelic requirement: {immuno_record['allelic_requirement']}, mechanism: {mechanism}. Skipping."
            )
            continue

        final_draft["publications"] = []
        for pmid in clingen_record["pmids"]:
            publication_data = fetch_pmid_info(api_url, pmid)
            if publication_data["authors"] is not None:
                final_draft["publications"].append(
                    {
                        "pmid": pmid,
                        "year": publication_data["year"],
                        "title": publication_data["title"],
                        "source": publication_data["source"],
                        "authors": publication_data["authors"],
                        "comment": "",
                        "families": None,
                        "ancestries": "",
                        "consanguineous": "unknown",
                        "affectedIndividuals": None,
                    }
                )

        final_draft["molecular_mechanism"] = {
            "name": mechanism,
            "support": "",
        }
        final_draft["mechanism_synopsis"] = []
        final_draft["mechanism_evidence"] = []

        final_draft["disease"] = {
            "disease_name": immuno_record["disease_name"],
            "cross_references": [],
        }

        final_draft["source_data"] = {"name": source}
        if "url" in clingen_record:
            final_draft["source_data"]["url"] = clingen_record["url"]

        final_draft["source_data"]["mechanism"] = clingen_record["mechanism"]
        mechanism_evidence = build_clingen_mechanism_evidence(clingen_record)
        if mechanism_evidence:
            final_draft["source_data"]["mechanism_evidence"] = mechanism_evidence

        final_draft["source_data"]["phenotypes"] = clingen_record["phenotypes"]

        disease_cross_references = []
        if "mondo_id" in clingen_record and clingen_record["mondo_id"] != "":
            disease_data = fetch_disease_info(api_url, clingen_record["mondo_id"])
            disease_cross_references.append(
                {
                    "source": "Mondo",
                    "identifier": clingen_record["mondo_id"],
                    "disease_name": disease_data["disease"].lower(),
                    "original_disease_name": disease_data["disease"],
                }
            )
        if (
            "disease_id" in clingen_record
            and clingen_record["disease_id"] != ""
            and clingen_record["disease_id"] != []
        ):
            omim_list = clingen_record["disease_id"].split(",")
            for omim_id in omim_list:
                if omim_id.startswith(("OMIM:", "MIM:")):
                    omim_id = omim_id.replace("OMIM:", "")
                    omim_id = omim_id.replace("MIM:", "")
                    if omim_id.strip().isdigit():
                        disease_data = fetch_disease_info(api_url, omim_id.strip())
                        disease_cross_references.append(
                            {
                                "source": "OMIM",
                                "identifier": omim_id.strip(),
                                "disease_name": disease_data["disease"].lower(),
                                "original_disease_name": disease_data["disease"],
                            }
                        )
                elif omim_id.startswith("MONDO:"):
                    mondo_id = omim_id.strip()
                    disease_data = fetch_disease_info(api_url, mondo_id)
                    disease_cross_references.append(
                        {
                            "source": "Mondo",
                            "identifier": mondo_id,
                            "disease_name": disease_data["disease"].lower(),
                            "original_disease_name": disease_data["disease"],
                        }
                    )

        # Save the disease name and cross references in the source field
        if "disease" in clingen_record:
            final_draft["source_data"]["disease"] = clingen_record["disease"]
        final_draft["source_data"]["disease_cross_references"] = (
            disease_cross_references
        )

        final_draft["session_name"] = build_session_name(
            immuno_record["gene_symbol"],
            immuno_record["allelic_requirement"],
            immuno_record["disease_name"],
        )

        # Check if the draft already exists based on the session name
        if final_draft["session_name"] in automatic_drafts:
            print(
                f"Draft record for session '{final_draft['session_name']}' already exists. Skipping insertion."
            )
            continue

        # print(f"Creating draft for {immuno_record['gene_symbol']} with disease {immuno_record['disease_name']}")

        # print(json.dumps(final_draft, indent=4))

        # Call G2P API to insert the curation draft
        handle_draft_record(
            final_draft,
            api_url,
            cookies,
            output_records,
        )


def main():
    parser = argparse.ArgumentParser(description="Create draft records")
    parser.add_argument(
        "--source",
        required=True,
        choices=["clingen", "immune", "g2p_internal"],
        help="Draft source: clingen, immune, or g2p_internal",
    )
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument(
        "--input_file",
        help="Gemini-enriched ClinGen JSON for clingen or immune",
    )
    inputs.add_argument(
        "--input_dir",
        help="Folder of association CSVs for g2p_internal; one gene and one draft per file",
    )
    parser.add_argument(
        "--immune_file",
        required=False,
        help="Required when --source is immune. Immunology workbook (xlsx).",
    )
    parser.add_argument(
        "--clingen_panel",
        required=False,
        help="ClinGen panel to process when --source is clingen",
    )
    parser.add_argument(
        "--genes_to_include",
        required=False,
        help="File containing gene symbols to include, one per line",
    )
    parser.add_argument(
        "--config", required=True, help="Config file with details to G2P API"
    )
    parser.add_argument(
        "--panel", required=True, help="G2P panel name e.g. 'Ear disorders'"
    )
    parser.add_argument(
        "--output_file",
        required=False,
        help="Output file to save the final draft records",
    )
    args = parser.parse_args()

    input_file = args.input_file
    input_dir = args.input_dir
    source = args.source
    panel_name = args.panel
    output_file = args.output_file
    immune_file = args.immune_file
    clingen_panel = args.clingen_panel
    genes_to_include = args.genes_to_include
    normalized_source = source.lower()

    if normalized_source == "immune" and not immune_file:
        sys.exit("ERROR: --immune_file is required when --source is immune")
    if normalized_source != "immune" and immune_file:
        sys.exit("ERROR: --immune_file can only be used when --source is immune")

    g2p_internal_inputs = None
    if normalized_source == "g2p_internal":
        if not input_dir:
            parser.error("--input_dir is required when --source is g2p_internal")
        try:
            g2p_internal_inputs = read_g2p_internal_inputs(input_dir, genes_to_include)
        except (OSError, UnicodeError, csv.Error, ValueError) as error:
            parser.error(str(error))
    elif not input_file:
        parser.error("--input_file is required when --source is clingen or immune")

    # Load the config file
    config = configparser.ConfigParser()
    config.read(args.config)

    try:
        api = config["api"]
    except KeyError:
        sys.exit("ERROR: 'api' missing from config file")
    else:
        api_url = api["api_url"]
        api_username = api["api_username"]
        api_password = api["api_password"]

    if input_file and not os.path.isfile(input_file):
        sys.exit(f"Invalid input file '{input_file}'")

    cookies = login(api_username, api_password, api_url)

    # Get all existing automatic drafts to check for duplicates before inserting new ones
    automatic_drafts = get_all_automatic_drafts(api_url, cookies)
    output_records = [] if output_file else None

    if normalized_source == "g2p_internal":
        print(f"Preparing drafts from g2p_internal directory: {input_dir}...")
        prepare_g2p_internal_draft_records(
            g2p_internal_inputs,
            panel_name,
            normalized_source,
            automatic_drafts,
            api_url,
            cookies,
            output_records,
        )
        print(f"Preparing drafts from g2p_internal directory: {input_dir}... done")
    elif normalized_source == "immune":
        # Prepare the immune panel genes
        print(f"Preparing drafts from immune file: {immune_file}...")
        prepare_draft_records_immuno(
            input_file,
            immune_file,
            panel_name,
            normalized_source,
            automatic_drafts,
            api_url,
            cookies,
            output_records,
        )
        print(f"Preparing drafts from immune file: {immune_file}... done")
    else:
        clingen_panel_message = (
            f"ClinGen panel: {clingen_panel}" if clingen_panel else "all ClinGen panels"
        )
        print(
            f"Preparing ClinGen drafts from Gemini input file: {input_file} "
            f"and {clingen_panel_message}..."
        )
        prepare_clingen_draft_records(
            input_file,
            panel_name,
            normalized_source,
            automatic_drafts,
            api_url,
            cookies,
            clingen_panel,
            genes_to_include,
            output_records,
        )
        print(
            f"Preparing ClinGen drafts from Gemini input file: {input_file} "
            f"and {clingen_panel_message}... done"
        )

    if output_file:
        write_draft_output(output_file, output_records)
        print(f"Draft records written to {output_file}")

    logout(api_url, cookies)


if __name__ == "__main__":
    main()
