import json
from pathlib import Path

from opencustody.cli import input_from_spec, main

EX = Path(__file__).resolve().parents[1] / "examples"


def test_ctpl_command(capsys):
    assert main(["ctpl", "--api", "30", "--temp-f", "100", "--json"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["ctl"] == 0.9821


def test_ticket_command(capsys):
    assert main(["ticket", "--iv", "1000", "--mf", "1.001", "--density", "860", "--temp-f", "80", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["net_standard_volume"] > 0


def test_prove_command(capsys):
    assert main(["prove", str(EX / "proving.json")]) == 0
    assert "meter factor" in capsys.readouterr().out


def test_uncertainty_command_all_examples(tmp_path, capsys):
    for f in sorted(EX.glob("uncertainty_*.json")):
        html = tmp_path / (f.stem + ".html")
        assert main(["uncertainty", str(f), "--seed", "1", "--html", str(html)]) == 0
        assert html.read_text(encoding="utf-8").startswith("<!DOCTYPE html>")


def test_input_spec_forms():
    assert input_from_spec("a", {"value": 1, "U": 0.2, "k": 2}).u == 0.1
    assert input_from_spec("a", {"value": 1, "half_width": 3 ** 0.5}).u == 1.0
    assert input_from_spec("a", {"readings": [1, 2, 3]}).dof == 2
    assert input_from_spec("a", {"value": 2, "rel_u": 0.1}).u == 0.2


def test_bad_input_returns_error_code(capsys):
    assert main(["ctpl", "--density", "500", "--temp-f", "60"]) == 1
