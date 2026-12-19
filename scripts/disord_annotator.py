import argparse
import time
import requests
import pandas as pd
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

MOBIDB_V1_BASE = "https://mobidb.org/api/v1"

OUTPUT_COLUMNS = [
    "accession",
    "coordinate_system",
    "feature",
    "evidence",
    "source",
    "annotation_id",
    "start",
    "end",
    "source_type",
    "source_id",
]


def create_session() -> requests.Session:
    """Create an HTTP session with automatic retries and backoff."""
    session = requests.Session()
    retries = Retry(
        total=3,
        backoff_factor=0.5,
        status_forcelist=[429, 500, 502, 503, 504],
    )
    session.mount("https://", HTTPAdapter(max_retries=retries))
    return session


def fetch_mobidb_entry(session: requests.Session,
    uniprot_id: str,
    feature: str = "disorder",
    evidence: str | None = "curated",
) -> dict | None:
    """Query MobiDB v1 /protein/{acc}/features for a single UniProt accession."""
    acc = uniprot_id.strip()
    url = f"{MOBIDB_V1_BASE}/protein/{acc}/features"

    params = {"feature": feature}
    if evidence:
        params["evidence"] = evidence

    response = session.get(url, params=params, timeout=15)
    if response.status_code == 404:
        return None
    response.raise_for_status()
    return response.json()


def extract_disorder_regions(entry: dict) -> list[dict]:
    """Flatten the MobiDB v1 features JSON into TSV-ready rows."""
    accession = entry.get("accession", "")
    coord_sys = entry.get("coordinate_system", "")

    rows = []
    for ann in entry.get("annotations", []):
        rows.append(
            {
                "accession": accession,
                "coordinate_system": coord_sys,
                "feature": ann.get("feature", ""),
                "evidence": ann.get("evidence", ""),
                "source": ann.get("source", ""),
                "annotation_id": ann.get("annotation_id", ""),
                "start": ann.get("start", ""),
                "end": ann.get("end", ""),
                "source_type": ann.get("source_type", ""),
                "source_id": ann.get("source_id", ""),
            }
        )
    return rows

def process_tsv(
    input_tsv: str,
    output_tsv: str,
    id_column: str = "uniprot_id",
    feature: str = "disorder",
    evidence: str | None = "curated",
    delay: float = 0.2,
) -> None:
    df_in = pd.read_csv(input_tsv, sep="\t")
    if id_column not in df_in.columns:
        raise ValueError(
            f"Column '{id_column}' not found in {input_tsv}. "
            f"Available columns: {list(df_in.columns)}"
        )

    uniprot_ids = df_in[id_column].dropna().astype(str).unique()
    # Configures the session so the caller can make a request
    session = create_session()
    all_rows = []

    for uid in uniprot_ids:
        try:
            entry = fetch_mobidb_entry(session, uid, feature=feature, evidence=evidence)
            if not entry:
                print(f"[NOT FOUND] {uid}")
                continue

            rows = extract_disorder_regions(entry)
            if not rows:
                print(f"[NO ANNOTATIONS] {uid}")
            else:
                all_rows.extend(rows)
                print(f"[OK] {uid}: {len(rows)} annotation(s)")

        except requests.RequestException as exc:
                print(f"[ERROR] {uid}: {exc}")

        time.sleep(delay)

    df_out = pd.DataFrame(all_rows, columns=OUTPUT_COLUMNS)
    df_out.to_csv(f"{output_tsv}/test_mobidb_annotation.tsv", sep="\t", index=False)
    print(f"\nSaved {len(df_out)} total annotations to '{output_tsv}'.")


def init_argparser():
    '''
    Initializes an argument parser
    '''

    parser = argparse.ArgumentParser(
        usage='%(prog)s',
        description='Annotating disordered regions for protein with MobiDB API', 
    )

    parser.add_argument('-gc', '--genomic_coordinates', required=True, help="Input TSV file")
    parser.add_argument('-out_dir', '--output_directory', required=True, help="Output directory")


    parser.add_argument(
        "--id_column", default="uniprot_id", help="Column name with UniProt accessions"
    )
    parser.add_argument(
        "--evidence",
        default="curated",
        help="Evidence filter (e.g., curated, derived, prediction). Pass 'all' for no filter.",
    )

    return parser

if __name__ == "__main__":
    args = init_argparser().parse_args()
    evidence = None if args.evidence.lower() == "all" else args.evidence

    process_tsv(
        input_tsv=args.genomic_coordinates,
        output_tsv=args.output_directory,
        id_column=args.id_column,
        evidence=evidence,
    )