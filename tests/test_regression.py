"""NOT known-answer tests: these lock the committed outputs, so a change to the code
or data that moves any paper number fails here."""
import subprocess
import sys
from conftest import ROOT


def run(script):
    return subprocess.run([sys.executable, str(ROOT / 'scripts' / script)], capture_output=True,
                          text=True, check=True, cwd=ROOT).stdout


def test_paper_numbers_unchanged():
    assert run('paper_numbers.py') == (ROOT / 'data/paper_numbers.txt').read_text()


def test_known_answer_output_unchanged():
    assert run('mf05_schedule.py') == (ROOT / 'data/mf05_known_answer_test.txt').read_text()


def test_schedules_unchanged(tmp_path):
    import build_schedules
    rows, _ = build_schedules.build()
    import csv, io
    buf = io.StringIO(newline='')
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\r\n')
    w.writeheader(); w.writerows(rows)
    assert buf.getvalue() == (ROOT / 'data/schedules.csv').read_text(newline='')
