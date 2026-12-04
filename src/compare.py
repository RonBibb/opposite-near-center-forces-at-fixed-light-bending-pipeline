"""Compare every scientific field in the replay to its archived certificate."""
import json
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
RUNTIME = {"elapsed_seconds", "platform", "python", "hostname", "affinity",
           "processes", "cpu_affinity", "workers"}


def check(expected_path, actual_path, excluded):
    expected = json.loads(expected_path.read_text())
    actual = json.loads(actual_path.read_text())
    differences = sorted(key for key in (expected.keys() | actual.keys()) - excluded
                         if key not in expected or key not in actual or expected[key] != actual[key])
    if differences or actual.get("status") != "PASS":
        raise SystemExit(f"{actual_path.name}: mismatch ({', '.join(differences)}) or failed controls")
    print(f"{actual_path.name}: PASS, all scientific fields match")


if __name__ == "__main__":
    out = Path(sys.argv[1])
    check(DATA / "certified_linux.json", out / "stiffness.json",
          RUNTIME | {"input_SHA256", "implementation_SHA256"})
    for cells, receipt in [(28, "central_coarse.json"), (64, "central_refined.json")]:
        check(DATA / receipt, out / f"central_{cells}.json", RUNTIME)
