"""
Validate an exported ADES PSV file with the MPC's ``iau-ades`` package (#51).

``valsubmit.py`` checks *XML* against the submission schema, so the PSV is first converted with
``psvtoxml.py``. Both are run as subprocesses in a scratch directory: they report on stdout, ``exit()`` on a
malformed PSV, and ``valsubmit`` writes a ``valsubmit.file`` into the current directory.
"""
import subprocess
import sys
import tempfile
from pathlib import Path


def validate_psv(psv_path):
    """``(ok, output)``: whether ``psv_path`` passes the ADES submission schema, with the tools' output."""
    psv = Path(psv_path).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        xml = Path(tmp) / "submission.xml"
        convert = subprocess.run([sys.executable, "-m", "ades.psvtoxml", str(psv), str(xml)],
                                 cwd=tmp, capture_output=True, text=True)
        if convert.returncode != 0 or not xml.exists():
            return False, f"psvtoxml failed:\n{convert.stdout}{convert.stderr}"
        check = subprocess.run([sys.executable, "-m", "ades.valsubmit", str(xml)],
                               cwd=tmp, capture_output=True, text=True)
    output = check.stdout + check.stderr
    return check.returncode == 0 and "submit is OK" in output and "has failed" not in output, output
