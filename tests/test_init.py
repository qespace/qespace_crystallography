r"""Tests of `qespace_crystallography` (package `__init__`)"""
import subprocess
import sys


def test_core_import_without_graphics():
    """Importing `qespace_crystallography` must not import any of the graphics libraries"""
    code = ('import sys, qespace_crystallography; '
            'print(",".join(m for m in ("matplotlib", "vispy", "PyQt6", "pyqtgraph", "networkx") '
            'if m in sys.modules))')
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, check=True)

    assert result.stdout.strip() == ''
