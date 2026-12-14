"""Fetch the clinical AN release and verify its provider checksum."""
import argparse
import hashlib
from pathlib import Path
import shutil
from urllib.request import Request, urlopen

URL = "https://figshare.com/ndownloader/files/65311251"
MD5 = "051419cfff28c81d430b89c6daab7501"
FILENAME = "daner.ED3.AN.MAF1.INFO6.NoFRQ.2026.05.21.vcf.gz"

def checksum(path):
    with path.open("rb") as stream:
        digest = hashlib.md5()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
        return digest.hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    target = args.output / FILENAME
    if target.exists():
        if checksum(target) != MD5:
            raise SystemExit("Existing input fails the provider checksum.")
        return
    temporary = target.with_suffix(".part")
    with urlopen(Request(URL, headers={"User-Agent": "Clinical AN GWAS retrieval"}), timeout=60) as response:
        with temporary.open("wb") as stream:
            shutil.copyfileobj(response, stream)
    if checksum(temporary) != MD5:
        raise SystemExit("Downloaded input fails the provider checksum.")
    temporary.replace(target)

if __name__ == "__main__":
    main()
