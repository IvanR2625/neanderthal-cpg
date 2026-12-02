import csv
import hashlib
from pathlib import Path
from tempfile import NamedTemporaryFile

import config


def main():
    count = 0
    with NamedTemporaryFile(
        mode="w", encoding="utf-8", newline="",
        dir=config.LOGS, delete=False
    ) as manifest:
        temporary_path = Path(manifest.name)

    try:
        with temporary_path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["sha256", "path"])

            for path in sorted(config.DATA_RAW.rglob("*")):
                if path.is_file():
                    with path.open("rb") as source:
                        digest = hashlib.file_digest(source, "sha256").hexdigest()
                    writer.writerow([digest, path.relative_to(config.ROOT)])
                    count += 1

        temporary_path.replace(config.CHECKSUMS)
    finally:
        temporary_path.unlink(missing_ok=True)

    message = f"Step 0.4 | Recorded SHA-256 checksums for {count} raw files."
    config.log(message)
    print(message)


if __name__ == "__main__":
    main()
