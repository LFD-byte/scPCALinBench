"""Download the raw data and check that it is exactly what we expect.

Reads   config/config.yaml          `sources`: which datasets the enabled tasks need
        metadata/sources.tsv        where each file comes from, provider md5, license
Checks  metadata/checksums.sha256   sha256 of every raw file we keep
Writes  data/raw/<dataset>/...      then makes the files read-only (raw data is never edited).

Run it again at any time: files that are already present and correct are
not downloaded again. Use --verify-only to check without downloading, and
--source NAME to handle one source only (the workflow runs one download job
per source, so the analysis of the small datasets starts while a large one is
still downloading).

The first time a source is used, its sha256 sums are not known yet. Run
`pixi run record-checksums` (this script with --record) once: it downloads
the source, checks the provider's md5 when sources.tsv has one, and adds the
sha256 sums to metadata/checksums.sha256. Review and commit that file.
"""

import argparse
import csv
import hashlib
import http.client
import os
import shutil
import stat
import sys
import tarfile
import tempfile
import time
import urllib.request
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "config.yaml"
SOURCES = ROOT / "metadata" / "sources.tsv"
CHECKSUMS = ROOT / "metadata" / "checksums.sha256"


def digest(path, algorithm):
    h = hashlib.new(algorithm)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def enabled_sources():
    """The rows of sources.tsv named in `sources` of config/config.yaml."""
    wanted = yaml.safe_load(CONFIG.read_text())["sources"]
    with open(SOURCES, newline="") as fh:
        rows = {row["name"]: row for row in csv.DictReader(fh, delimiter="\t")}
    unknown = [name for name in wanted if name not in rows]
    if unknown:
        sys.exit(f"ERROR: not in metadata/sources.tsv: {', '.join(unknown)}")
    return [rows[name] for name in wanted]


def belongs(name, source):
    """Is the raw file `name` part of this source?"""
    dest = source["dest"].rstrip("/")
    return name == dest or name.startswith(dest + "/")


def read_checksums():
    expected = {}
    if CHECKSUMS.exists():
        for line in CHECKSUMS.read_text().splitlines():
            if line.strip():
                value, name = line.split(maxsplit=1)
                expected[name.strip().lstrip("*")] = value
    return expected


def write_checksums(expected):
    lines = [f"{value}  {name}\n" for name, value in sorted(expected.items())]
    CHECKSUMS.write_text("".join(lines))


def verify(expected):
    """Return the files that are missing or have the wrong checksum."""
    bad = []
    for name, value in expected.items():
        path = ROOT / name
        if not path.exists():
            bad.append((name, "missing"))
        elif digest(path, "sha256") != value:
            bad.append((name, "checksum differs"))
    return bad


def download(url, dest, attempts=5):
    print(f"  downloading {url}", flush=True)
    request = urllib.request.Request(url, headers={"User-Agent": "curl/8 (scPCALinBench)"})
    for attempt in range(1, attempts + 1):
        try:
            # timeout: give up if the server sends nothing for 60 s
            with urllib.request.urlopen(request, timeout=60) as response, open(dest, "wb") as out:
                total = int(response.headers.get("Content-Length") or 0)
                done, shown = 0, -1
                while chunk := response.read(1 << 20):
                    out.write(chunk)
                    done += len(chunk)
                    if total and done * 10 // total > shown:  # progress every 10%
                        shown = done * 10 // total
                        print(f"  {done / 1e6:.0f} of {total / 1e6:.0f} MB", flush=True)
                # A server can answer without sending the file (for example a page that
                # asks a browser to prove it is not a robot): say so instead of saving it.
                if done == 0 or response.status not in (None, 200):
                    sys.exit(f"ERROR {url}: no file received (HTTP status {response.status}, {done} bytes, "
                             f"final address {response.url}).\nResponse headers:\n{response.headers}")
            return
        except (OSError, http.client.HTTPException) as err:  # network hiccup: wait and try again
            if attempt == attempts:
                raise
            # Data repositories (Zenodo above all) sometimes stop answering for a few
            # minutes: wait longer each time (30, 60, 90, 120 s) before giving up.
            print(f"  attempt {attempt} failed ({err}); retrying in {30 * attempt} s", flush=True)
            time.sleep(30 * attempt)


def replace(path):
    """Remove a (read-only) leftover so a fresh copy can be written."""
    if path.exists():
        os.chmod(path, stat.S_IWUSR | stat.S_IRUSR)
        path.unlink()


def fetch(source, tmp):
    """Download one source into data/raw/ and return the files it wrote."""
    archive = Path(tmp) / source["name"]
    download(source["url"], archive)
    md5 = digest(archive, "md5")
    if source["md5"]:
        if md5 != source["md5"]:
            sys.exit(f"ERROR {source['name']}: md5 {md5} does not match the provider's {source['md5']}")
        print(f"  md5 matches the provider ({md5})", flush=True)
    else:
        print(f"  WARNING no provider md5 in metadata/sources.tsv for {source['name']}; "
              f"the download has md5 {md5}: compare it with the provider's page and record it", flush=True)
    dest = ROOT / source["dest"]
    written = []
    if source["unpack"] == "tar":
        dest.mkdir(parents=True, exist_ok=True)
        with tarfile.open(archive) as tar:
            for member in tar.getmembers():
                if member.isfile():
                    member.name = Path(member.name).name  # drop the folders inside the archive
                    replace(dest / member.name)
                    tar.extract(member, dest, filter="data")
                    written.append(dest / member.name)
    else:
        dest.parent.mkdir(parents=True, exist_ok=True)
        replace(dest)
        shutil.copyfile(archive, dest)
        written.append(dest)
    return [path.relative_to(ROOT).as_posix() for path in written]


def make_read_only(expected):
    for name in expected:
        path = ROOT / name
        mode = path.stat().st_mode
        os.chmod(path, mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--verify-only", action="store_true", help="only check the files")
    parser.add_argument("--record", action="store_true",
                        help="download sources that have no sha256 sums yet and record them")
    parser.add_argument("--source", help="only this source (a name in metadata/sources.tsv)")
    args = parser.parse_args()

    sources = enabled_sources()
    if args.source:
        sources = [s for s in sources if s["name"] == args.source]
        if not sources:
            sys.exit(f"ERROR: {args.source} is not one of the sources in config/config.yaml")
    recorded = read_checksums()
    new = [s for s in sources if not any(belongs(name, s) for name in recorded)]
    (ROOT / "data").mkdir(exist_ok=True)

    if new and not args.record:
        sys.exit(f"ERROR: no sha256 sums in metadata/checksums.sha256 for: {', '.join(s['name'] for s in new)}.\n"
                 "Run `pixi run record-checksums` once, review metadata/checksums.sha256 and commit it.")
    if new:
        # temporary files go inside the project, on the same disk as the data
        with tempfile.TemporaryDirectory(dir=ROOT / "data") as tmp:
            for source in new:
                print(f"{source['name']}: recording checksums", flush=True)
                for name in fetch(source, tmp):
                    recorded[name] = digest(ROOT / name, "sha256")
                write_checksums(recorded)  # after every source, so one failure does not lose the others
        print(f"Wrote {CHECKSUMS.relative_to(ROOT)}: review and commit it")

    # only the files of the enabled sources are checked
    expected = {name: value for name, value in recorded.items() if any(belongs(name, s) for s in sources)}
    bad = verify(expected)
    if bad and not args.verify_only:
        with tempfile.TemporaryDirectory(dir=ROOT / "data") as tmp:
            for source in sources:
                targets = [name for name, _ in bad if belongs(name, source)]
                if targets:
                    print(f"{source['name']}: {len(targets)} file(s) to fetch", flush=True)
                    fetch(source, tmp)
        bad = verify(expected)

    for name, problem in bad:
        print(f"FAILED {name}: {problem}")
    if bad:
        sys.exit(f"{len(bad)} of {len(expected)} raw files are missing or changed")
    make_read_only(expected)
    print(f"OK: all {len(expected)} raw files present, sha256 verified, read-only")


if __name__ == "__main__":
    main()
