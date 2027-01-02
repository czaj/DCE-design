"""The command line: check mode and the failure line."""
import json
import os

import reference as ref
from dcedesign.cli import convert, main

PILOT = os.path.join(ref.ROOT, "examples", "pilot.json")


def last_line(capsys):
    out = capsys.readouterr().out.strip().splitlines()
    assert out[-1].startswith("DCE_RESULT ")
    return json.loads(out[-1][len("DCE_RESULT "):])


def test_check_mode(capsys):
    assert main([PILOT, "", "Check", "true"]) == 0
    s = last_line(capsys)
    assert s["ok"] is True and s["mode"] == "check" and s["rows"] == 12 and s["blocks"] == 3
    assert s["columns"][0] == {"Column": "a.access", "Levels": "[0 1]", "MinCount": "[6 6]", "MaxCount": "[6 6]"}
    assert len(s["models"][0]["reading"]) == 4


def test_failure(capsys, tmp_path):
    assert main([str(tmp_path / "missing.json"), "", "Check", "true"]) == 1
    s = last_line(capsys)
    assert s["ok"] is False and s["error"] == "dce:spec:file"
    bad = tmp_path / "bad.json"
    bad.write_text('{"alternatives": ["a", "b"], "rows": 1}')
    assert main([str(bad), "", "Check", "true"]) == 1
    assert last_line(capsys)["error"] == "dce:spec:rows"
    assert main([PILOT, "", "Check"]) == 1
    assert last_line(capsys)["error"] == "dce:options:pairs"


def test_words():
    assert convert("Restarts", "3") == 3 and convert("Tol", "1e-6") == 1e-6 and convert("Check", "TRUE") is True
    assert convert("Name", "2024") == "2024" and convert("Parallel", "auto") == "auto" and convert("MaxTime", "Inf") == float("inf")
    assert convert("Blocks", "[1 1 2 2]") == [1, 1, 2, 2]
