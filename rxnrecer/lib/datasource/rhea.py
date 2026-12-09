"""Lightweight client helpers for Rhea reaction tables."""

from __future__ import annotations

import gzip
import re
from io import StringIO

import pandas as pd
import requests
from requests.adapters import HTTPAdapter, Retry

RHEA_DOWNLOAD_BASE_URL = "https://ftp.expasy.org/databases/rhea"
DEFAULT_TIMEOUT: int = 60
DEFAULT_RETRIES: int = 5
BACKOFF_FACTOR: float = 0.25


def get_http_session() -> requests.Session:
    session = requests.Session()
    retries = Retry(total=DEFAULT_RETRIES, backoff_factor=BACKOFF_FACTOR, status_forcelist=[500, 502, 503, 504])
    session.mount("https://", HTTPAdapter(max_retries=retries))
    return session

def fetch_rhea_reactions_smiles(timeout: int = DEFAULT_TIMEOUT) -> pd.DataFrame:
    """Fetch the official Rhea reaction SMILES TSV."""
    with get_http_session() as session:
        response = session.get(f"{RHEA_DOWNLOAD_BASE_URL}/tsv/rhea-reaction-smiles.tsv", timeout=timeout)
        response.raise_for_status()
    return pd.read_csv(StringIO(response.text), sep="\t", names=["RHEA_ID", "REACTION_SMILES"])


def get_rhea_reactions(timeout: int = DEFAULT_TIMEOUT) -> pd.DataFrame:
    """Read master reactions from ExPASy using the website export's column names."""
    with get_http_session() as session:
        directions = session.get(f"{RHEA_DOWNLOAD_BASE_URL}/tsv/rhea-directions.tsv", timeout=timeout)
        directions.raise_for_status()
        reactions = session.get(f"{RHEA_DOWNLOAD_BASE_URL}/txt/rhea-reactions.txt.gz", timeout=timeout)
        reactions.raise_for_status()

    direction_table = pd.read_csv(StringIO(directions.text), sep="\t", usecols=["RHEA_ID_MASTER"], dtype=str)
    master_ids = {f"RHEA:{value}" for value in direction_table["RHEA_ID_MASTER"]}
    chebi_ids = re.compile(r"CHEBI:\d+")
    rows = []
    fields: dict[str, str] = {}
    field = ""
    for line in gzip.decompress(reactions.content).decode("utf-8").splitlines():
        if line == "///":
            reaction_id = fields.get("ENTRY")
            if reaction_id in master_ids:
                rows.append((
                    reaction_id,
                    fields["DEFINITION"],
                    ";".join(chebi_ids.findall(fields["EQUATION"])),
                    ";".join(f"EC:{number}" for number in fields.get("ENZYME", "").split()) or None,
                ))
            fields.clear()
            field = ""
            continue

        # The first 12 characters hold the key, or spaces on continuation lines.
        key, value = line[:12].strip(), line[12:].strip()
        if key:
            field = key
            fields[field] = value
        elif field and value:
            fields[field] += f" {value}"

    if not master_ids or len(rows) != len(master_ids) or {row[0] for row in rows} != master_ids:
        raise ValueError("ExPASy Rhea reaction and direction files have different master reaction IDs")

    return pd.DataFrame(rows, columns=["Reaction identifier", "Equation", "ChEBI identifier", "EC number"])
