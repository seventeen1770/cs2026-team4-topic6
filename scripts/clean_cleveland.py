"""Clean the Team 4 UCI Cleveland CSV-format source using the Python standard library."""
import argparse
import csv
import hashlib
from collections import Counter
from decimal import Decimal
from pathlib import Path

COLUMNS = "age sex cp trestbps chol fbs restecg thalach exang oldpeak slope ca thal num".split()
DOMAINS = {
    "sex": {0, 1}, "cp": {1, 2, 3, 4}, "fbs": {0, 1}, "restecg": {0, 1, 2},
    "exang": {0, 1}, "slope": {1, 2, 3}, "ca": {0, 1, 2, 3}, "thal": {3, 6, 7},
    "num": {0, 1, 2, 3, 4},
}

def clean(source, destination):
    if source.resolve() == destination.resolve():
        raise ValueError("Choose a separate output path; the raw input must remain unchanged.")
    missing = Counter()
    parsed = []
    with source.open(encoding="utf-8-sig", newline="") as handle:
        for line, raw in enumerate(csv.reader(handle), 1):
            if len(raw) != len(COLUMNS):
                raise ValueError(f"Row {line}: expected {len(COLUMNS)} fields, got {len(raw)}")
            record = []
            for column, token in zip(COLUMNS, raw):
                token = token.strip()
                if token in {"?", ""}:
                    missing[column] += 1
                    record.append(None)
                    continue
                val = Decimal(token)
                if not val.is_finite() or (column != "oldpeak" and val != val.to_integral_value()):
                    raise ValueError(f"Row {line}: invalid numeric value in {column}")
                if column in DOMAINS and val not in DOMAINS[column]:
                    raise ValueError(f"Row {line}: invalid category code in {column}")
                record.append(format(val.normalize(), "f") if column == "oldpeak" else int(val))
            parsed.append(record)
    if not parsed:
        raise ValueError("Input contains no observations")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(COLUMNS + ["heart_disease"])
        for record in parsed:
            out.writerow(record + [None if record[-1] is None else int(record[-1] > 0)])
    target = Counter(row[-1] for row in parsed)
    duplicates = sum(n - 1 for n in Counter(map(tuple, parsed)).values())
    print(f"rows={len(parsed)}, raw_columns={len(COLUMNS)}, output_columns={len(COLUMNS)+1}")
    print(f"missing={dict(missing)}, diagnosis_counts={dict(sorted(target.items(), key=lambda kv: str(kv[0])))}")
    print(f"duplicate_records_beyond_first={duplicates} (retained)")
    print(f"input_sha256={hashlib.sha256(source.read_bytes()).hexdigest()}")
    print(f"output_sha256={hashlib.sha256(destination.read_bytes()).hexdigest()}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    clean(args.source, args.destination)
