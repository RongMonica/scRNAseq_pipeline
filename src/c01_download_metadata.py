from pathlib import Path
import re
import requests
from b01_audit import scRNAseq_ROOT

# Full-cohort configuration
GEO_ACCESSION = "GSE235063"
EXPECTED_PATIENTS = 28
EXPECTED_SAMPLES = 75

BASE = "https://ftp.ncbi.nlm.nih.gov/geo"

DATA_DIR = (
    scRNAseq_ROOT / "data" / "metadata" / GEO_ACCESSION
)

DATA_DIR.mkdir(parents=True, exist_ok=True)

session = requests.Session()

# Retrieve all sample accession numbers.
url = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
    "?acc=GSE235063&targ=self&form=text&view=full"
)

response = session.get(url, timeout=60)
response.raise_for_status()

samples = sorted(set(re.findall(
    r"^!Series_sample_id\s*=\s*(GSM\d+)",
    response.text,
    flags=re.MULTILINE
)))

print(f"Found {len(samples)} samples")

assert len(samples) == 75, "Unexpected sample count"

for i, gsm in enumerate(samples, 1):
    prefix = gsm[:-3] + "nnn"
    directory = f"{BASE}/samples/{prefix}/{gsm}/suppl/"

    try:
        response = session.get(directory, timeout=60)
        response.raise_for_status()

        filenames = sorted(set(re.findall(
            r'href="([^"]*processed_metadata\.tsv\.gz)"',
            response.text
        )))

        if len(filenames) != 1:
            print(f"WARNING: {gsm}: {filenames}")
            continue

        filename = filenames[0]
        destination = DATA_DIR / filename

        if destination.exists():
            print(f"[{i}/75] Already exists: {filename}")
            continue

        response = session.get(
            directory + filename, timeout=120
        )
        response.raise_for_status()

        # Verify gzip file signature.
        if response.content[:2] != b"\x1f\x8b":
            raise ValueError("Invalid gzip file")

        destination.write_bytes(response.content)
        print(f"[{i}/75] Downloaded: {filename}")

    except Exception as e:
        print(f"ERROR: {gsm}: {e}")

print("Total downloaded:",
      len(list(DATA_DIR.glob("*processed_metadata.tsv.gz"))))
