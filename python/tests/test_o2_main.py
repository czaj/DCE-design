"""The command line itself: the words, a real process, and what MATLAB's dce_cli does not have (work package M1-O2).

The comparison with MATLAB run for run is in test_o2_cli.py. Here: how the
words of a command line become arguments, the forms without an output
folder, the text of the ``DCE_RESULT`` line, failures of the package itself,
one design made, found again and evaluated through ``python -m dcedesign`` in
processes of their own, and (slow) the gold specifications of
``tests/ai_tasks/tasks.json`` at the default effort.
"""
import contextlib
import io
import json
import os
import pathlib
import subprocess
import sys

import numpy as np
import pytest

import reference as ref
from dcedesign import cli
from dcedesign.errors import DceError

PILOT = os.path.join(ref.ROOT, "examples", "pilot.json")
QUICK = ["Restarts", "2", "Kicks", "4"]
PREFIX = "DCE_RESULT "


def run(argv):
    """``cli.main`` with its two streams: (exit status, standard output, error stream)."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(argv)
    return code, out.getvalue(), err.getvalue()


def last(out):
    lines = out.splitlines()
    assert lines[-1].startswith(PREFIX)
    return json.loads(lines[-1][len(PREFIX):])


# ---------------------------------------------------------------------------- words
def test_words_of_the_command_line():
    assert cli.parse_argv(["s.json", "out", "Restarts", "3", "Seed", "7"]) == ("s.json", "out", ["Restarts", 3, "Seed", 7])
    assert cli.parse_argv(["s.json", "out"]) == ("s.json", "out", [])
    assert cli.parse_argv(["s.json", "", "Check", "true"]) == ("s.json", "", ["Check", True])         # MATLAB's form
    assert cli.parse_argv(["s.json", "Check", "true"]) == ("s.json", None, ["Check", True])            # without a folder
    assert cli.parse_argv(["s.json", "check", "TRUE"]) == ("s.json", None, ["check", True])
    assert cli.parse_argv(["s.json"]) == ("s.json", None, [])
    # a folder called check is a folder unless the words after the specification pair up
    assert cli.parse_argv(["s.json", "check"]) == ("s.json", "check", [])
    assert cli.parse_argv(["s.json", "check", "Seed", "2"]) == ("s.json", "check", ["Seed", 2])
    # a forgotten value stays an odd number of words: dce:options:pairs, not a wrong pairing
    assert cli.parse_argv(["s.json", "out", "Verbose"]) == ("s.json", "out", ["Verbose"])
    spec, folder, pairs = cli.parse_argv(["s.json", "out", "Evaluate", "12.csv", "Name", "2024", "Cost", "b_cost", "Simulate", "1",
                                          "Respondents", "300", "MaxTime", "inf", "Tol", "1e-6", "Blocks", "1,1,2,2", "Overwrite", "maybe",
                                          "Parallel", "auto", "Verbose", "true", "Start", "old.csv", "Kicks", "-1", "DrawType", "halton"])
    assert dict(zip(pairs[::2], pairs[1::2])) == {
        "Evaluate": "12.csv", "Name": "2024", "Cost": "b_cost", "Simulate": True, "Respondents": 300, "MaxTime": float("inf"),
        "Tol": 1e-6, "Blocks": [1, 1, 2, 2], "Overwrite": "maybe", "Parallel": "auto", "Verbose": True, "Start": "old.csv", "Kicks": -1,
        "DrawType": "halton"}
    assert type(pairs[pairs.index("Respondents") + 1]) is int


def test_result_line_is_matlabs_json():
    """Compact, plain ASCII, numbers as jsonencode writes them; NaN and Inf are null, an empty value is []."""
    s = {"a": float("nan"), "b": float("inf"), "c": None, "d": [], "e": 1.0, "f": 0.1, "g": True, "h": "\u017c\"\\/\n", "i": 1e-5,
         "j": 123456789012.0, "k": np.float64(2.5), "l": np.int64(3), "m": "\U0001F600", "n": "\x7f~", "o": {"p": [1, [2.5, "x"]]},
         "q": 0.1194467264310821, "r": np.array([1.0, 2.0]), "s": False, "t": 1e6, "u": 557.69712043758284, "v": 1 / 3}
    assert cli.result_line(s) == (
        'DCE_RESULT {"a":null,"b":null,"c":[],"d":[],"e":1,"f":0.1,"g":true,"h":"\\u017c\\"\\\\/\\n","i":1E-5,"j":1.23456789012E+11,'
        '"k":2.5,"l":3,"m":"\\ud83d\\ude00","n":"\\u007f~","o":{"p":[1,[2.5,"x"]]},"q":0.1194467264310821,"r":[1,2],"s":false,'
        '"t":1.0E+6,"u":557.69712043758284,"v":0.33333333333333331}')
    back = json.loads(cli.result_line(s)[len(PREFIX):])
    assert back["h"] == s["h"] and back["m"] == s["m"] and back["n"] == s["n"] and back["u"] == s["u"]
    assert cli.struct_array([{"a": 1}]) == {"a": 1} and cli.struct_array([{"a": 1}, {"a": 2}]) == [{"a": 1}, {"a": 2}]


# ---------------------------------------------------------------------------- without an output folder
def test_check_without_a_folder():
    code, out, err = run([PILOT, "Check", "true"])
    code2, out2, _ = run([PILOT, "", "Check", "true"])
    assert code == 0 == code2 and err == "" and out.count("\n") == 1
    s, s2 = last(out), last(out2)
    assert s["mode"] == "check" and s["rows"] == 12 and len(s["models"]) == 1
    # the two forms print the same line; only the advice quotes a speed that is measured each time
    assert {k: v for k, v in s.items() if k != "advice"} == {k: v for k, v in s2.items() if k != "advice"}


def test_no_folder_and_no_check(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for argv in ([PILOT], [PILOT, "Check", "false"]):
        code, out, err = run(argv)
        s = last(out)
        assert code == 1 and s["ok"] is False and s["error"] == "dce:export:file" and "output folder" in s["message"]
        assert err.strip() == s["message"]
    assert os.listdir(tmp_path) == []


def test_empty_folder_is_the_current_folder(tmp_path, monkeypatch):
    """As in MATLAB; the paths under files are full all the same."""
    monkeypatch.chdir(tmp_path)
    code, out, _ = run([PILOT, ""] + QUICK)
    s = last(out)
    assert code == 0 and sorted(os.listdir(tmp_path)) == ["pilot.json", "pilot.xlsx", "pilot_design.csv", "pilot_long.csv", "pilot_report.txt"]
    assert all(os.path.isabs(v) and os.path.dirname(v) == str(tmp_path) for v in s["files"].values())
    code, out, _ = run([PILOT, ""] + QUICK)                         # and they are found there before the next search
    assert code == 1 and last(out)["error"] == "dce:export:exists"


def test_help():
    code, out, _ = run([])
    assert code == 2 and "python -m dcedesign spec.json outfolder" in out
    code, out, _ = run(["--help"])
    assert code == 0 and "DCE_RESULT" in out


# ---------------------------------------------------------------------------- the function with typed values
def test_function_with_typed_values(tmp_path, capsys):
    s = cli.cli(pathlib.Path(PILOT), tmp_path / "a", "Restarts", 2, "Kicks", 4, "Seed", 7)
    out = capsys.readouterr().out
    assert json.loads(json.dumps(last(out))) == json.loads(cli.result_line(s)[len(PREFIX):])       # what it returns is what it printed
    assert s["ok"] is True and s["seed"] == 7 and isinstance(s["models"], dict) and s["files"]["design"].endswith("pilot_design.csv")
    with open(PILOT, encoding="utf-8") as f:
        spec = json.load(f)
    spec["name"] = "from a dict"
    s2 = cli.cli(spec, str(tmp_path / "b"), "Restarts", 2, "Kicks", 4, "Seed", 7)
    assert s2["objective"] == s["objective"] and os.path.basename(s2["files"]["json"]) == "from_a_dict.json"
    assert cli.cli(spec, None, "Check", True)["mode"] == "check"
    capsys.readouterr()
    # MATLAB's strictness: text is not a logical value
    for pairs in (("Overwrite", "false"), ("Check", "true"), ("Simulate", "1")):
        with pytest.raises(DceError) as e:
            cli.cli(PILOT, tmp_path / "c", *pairs)
        assert e.value.identifier == "dce:options:value" and last(capsys.readouterr().out)["error"] == "dce:options:value"
    assert not (tmp_path / "c").exists()


# ---------------------------------------------------------------------------- failures that MATLAB does not have
def test_a_part_that_is_not_ported_ends_in_a_clean_failure(tmp_path, monkeypatch):
    """A model that this package cannot search yet (panel models until M3-L2): identifier, message, status 1, no files."""
    import importlib

    module = importlib.import_module("dcedesign.design")

    def not_yet(spec, **options):
        raise NotImplementedError("design: the panel stage is work package M3-L2 (see python/PLAN.md)")

    monkeypatch.setattr(module, "design", not_yet)
    code, out, err = run([PILOT, str(tmp_path / "out")] + QUICK)
    s = last(out)
    assert code == 1 and s == {"ok": False, "error": "dce:python:notImplemented",
                               "message": "design: the panel stage is work package M3-L2 (see python/PLAN.md)"}
    assert err.strip() == s["message"] and "Traceback" not in err and not (tmp_path / "out").exists()


def test_an_error_of_the_package_itself(tmp_path, monkeypatch):
    import importlib

    module = importlib.import_module("dcedesign.design")

    def broken(spec, **options):
        raise ZeroDivisionError("division by zero")

    monkeypatch.setattr(module, "design", broken)
    code, out, err = run([PILOT, str(tmp_path / "out")] + QUICK)
    s = last(out)
    assert code == 1 and s == {"ok": False, "error": "python:ZeroDivisionError", "message": "division by zero"}
    assert "Traceback" in err and "ZeroDivisionError" in err


def test_files_of_an_earlier_step_stay_after_a_late_error(tmp_path, monkeypatch):
    """Whatever is printed before the error stays before the failure line, which is the last line."""
    import importlib

    module = importlib.import_module("dcedesign.export")
    real = module.export

    def fails_late(result, folder=".", **options):
        real(result, folder, **options)
        raise DceError("export:write", "Cannot write %s.", "the last file")

    monkeypatch.setattr(module, "export", fails_late)
    code, out, _ = run([PILOT, str(tmp_path / "out")] + QUICK)
    lines = out.splitlines()
    assert code == 1 and last(out) == {"ok": False, "error": "dce:export:write", "message": "Cannot write the last file."}
    assert sum(" saved to: " in x for x in lines[:-1]) == 5 and len(os.listdir(tmp_path / "out")) == 5


def test_without_openpyxl_the_result_says_that_the_workbook_is_missing(tmp_path, monkeypatch):
    """The other files are written; ``files`` has no xlsx and ``notes`` says why (the missing .mat is not a note)."""
    import importlib

    module = importlib.import_module("dcedesign.export")
    monkeypatch.setattr(module, "have_openpyxl", lambda: False)
    code, out, _ = run([PILOT, str(tmp_path / "out")] + QUICK)
    s = last(out)
    assert code == 0 and list(s["files"]) == ["design", "long", "report", "json"]
    assert s["notes"][-1] == module.NO_XLSX and module.NO_MAT not in s["notes"]
    lines = out.splitlines()
    assert "Note: " + module.NO_MAT in lines and "Note: " + module.NO_XLSX in lines
    assert lines[-2].startswith("Result in JSON saved to: ")
    # a workbook of an earlier run is then no obstacle either
    (tmp_path / "again").mkdir()
    (tmp_path / "again" / "pilot.xlsx").write_text("old")
    assert run([PILOT, str(tmp_path / "again")] + QUICK)[0] == 0


# ---------------------------------------------------------------------------- real processes
NAME = "\u017b\u00f3\u0142w \u0142\u0105ka"
NOTE = "Priors: \u017ar\u00f3d\u0142o 2025."


@pytest.fixture(scope="module")
def processes(tmp_path_factory):
    """Three runs of ``python -m dcedesign`` in processes of their own, started together (an import takes seconds).

    made: a design into outputs/design_v1, as AGENTS.md writes the call.
    again: the same call for a folder in which one of the files exists.
    ascii: a specification with a name outside ASCII and ``Verbose 1``, on a console that can show only ASCII.
    """
    tmp = tmp_path_factory.mktemp("o2_process")
    env = dict(os.environ, PYTHONPATH=os.path.join(ref.ROOT, "python"), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env.pop("PYTHONIOENCODING", None)
    os.makedirs(tmp / "taken")
    (tmp / "taken" / "pilot_long.csv").write_text("old", encoding="utf-8")
    with open(PILOT, encoding="utf-8") as f:
        spec = json.load(f)
    spec["name"], spec["notes"] = NAME, [NOTE]
    with open(tmp / "spec.json", "w", encoding="utf-8") as f:
        json.dump(spec, f, ensure_ascii=False)
    calls = {"made": ([PILOT, "outputs/design_v1"] + QUICK + ["Seed", "7"], env),
             "again": ([PILOT, "taken"] + QUICK + ["Seed", "7"], env),
             "ascii": (["spec.json", "out", "Verbose", "1"] + QUICK, dict(env, PYTHONIOENCODING="ascii"))}
    started = {k: subprocess.Popen([sys.executable, "-m", "dcedesign"] + args, cwd=str(tmp), env=e, stdout=subprocess.PIPE,
                                   stderr=subprocess.PIPE) for k, (args, e) in calls.items()}
    done = {}
    for k, p in started.items():
        out, err = p.communicate(timeout=600)
        done[k] = (p.returncode, out, err)
    return tmp, done


def test_through_a_real_process(processes):
    """AGENTS.md, step 5, with ``python -m dcedesign``: exit status, last line, files."""
    tmp, done = processes
    code, stdout, stderr = done["made"]
    out = stdout.decode("ascii").splitlines()
    assert code == 0 and stderr == b""
    s = last("\n".join(out))
    assert s["ok"] is True and s["name"] == "pilot" and s["rows"] == 12 and s["blocks"] == 3 and s["seed"] == 7
    assert s["constraintsOK"] is True and s["duplicateTasks"] == 0 and s["frequenciesOK"] is True and s["models"]["identified"] is True
    assert list(s["files"]) == ["design", "long", "report", "json", "xlsx"]
    folder = str(tmp / "outputs" / "design_v1")
    for path in s["files"].values():
        assert os.path.dirname(path) == folder and os.path.getsize(path) > 0
    assert sorted(os.listdir(folder)) == sorted(os.path.basename(v) for v in s["files"].values())
    saved = [x for x in out if " saved to: " in x]
    assert [x.split(" saved to: ")[1] for x in saved] == list(s["files"].values()) and saved[-1].startswith("Results saved to: ")
    assert out[-2] == saved[-1]                                     # the workbook last, then the result
    with open(s["files"]["json"], encoding="utf-8") as f:
        assert json.load(f)["objective"] == s["objective"]


def test_a_failed_run_of_a_real_process(processes):
    """A file exists: found before the search, exit status 1, the failure line last, the message on the error stream."""
    tmp, done = processes
    code, stdout, stderr = done["again"]
    s = last(stdout.decode("ascii"))
    assert code == 1 and s["ok"] is False and s["error"] == "dce:export:exists"
    assert s["message"].startswith(str(tmp / "taken" / "pilot_long.csv") + " already exists.")
    assert stderr.decode().strip() == s["message"] and stdout.count(b"\n") == 1
    assert os.listdir(tmp / "taken") == ["pilot_long.csv"] and (tmp / "taken" / "pilot_long.csv").read_text(encoding="utf-8") == "old"


def test_a_console_that_cannot_show_the_letters(processes):
    """Names outside ASCII never stop the run: the result line is ASCII, the report is printed with escapes."""
    tmp, done = processes
    code, stdout, stderr = done["ascii"]
    assert code == 0, stderr.decode("ascii", "replace")
    s = last(stdout.decode("ascii"))
    assert s["name"] == NAME and s["notes"][0] == NOTE
    assert b'Design "\\u017b\\xf3\\u0142w \\u0142\\u0105ka"' in stdout
    with open(s["files"]["report"], encoding="utf-8") as f:
        assert NAME in f.read()


def test_entry_points_are_declared():
    with open(os.path.join(ref.ROOT, "python", "pyproject.toml"), encoding="utf-8") as f:
        assert 'dcedesign = "dcedesign.cli:main"' in f.read()
    assert os.path.isfile(os.path.join(ref.ROOT, "python", "dcedesign", "__main__.py"))


# ---------------------------------------------------------------------------- the gold specifications of the AI tasks
def _tasks():
    file = os.path.join(ref.ROOT, "tests", "ai_tasks", "tasks.json")
    if not os.path.isfile(file):
        return []
    with open(file, encoding="utf-8") as f:
        return json.load(f)


EXPECTED_FAILURE = {"t22_infeasible": "dce:search:infeasible"}


@pytest.mark.slow
@pytest.mark.parametrize("task", _tasks(), ids=lambda t: t["id"])
def test_gold_specification_of_an_ai_task(task, tmp_path, request):
    """Default effort, as an agent would run it. Every one is ok, panel models included."""
    if not ("slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    if task["expect"].get("goldFromNgene"):
        spec = tmp_path / (task["id"] + ".ngs")
        spec.write_text(task["ngene"], encoding="utf-8")
    else:
        spec = tmp_path / (task["id"] + ".json")
        spec.write_text(json.dumps(task["gold"]), encoding="utf-8")
    code, out, _ = run([str(spec), str(tmp_path / "out")])
    s = last(out)
    if task["id"] in EXPECTED_FAILURE:
        assert code == 1 and s["error"] == EXPECTED_FAILURE[task["id"]]
        return
    assert code == 0 and s["ok"] is True, s
    assert s["constraintsOK"] is True and s["frequenciesOK"] is True and s["duplicateTasks"] == 0 or task["expect"]["kind"] != "efficient"
    assert all(os.path.isfile(v) for v in s["files"].values()) and len(s["files"]) == 5
