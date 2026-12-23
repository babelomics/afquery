"""Reading a BED needs pandas and pyranges; querying a database does not."""

import subprocess
import sys


def test_cli_does_not_load_bed_libraries():
    code = (
        "import sys, afquery.cli; "
        "print(sorted({'pandas', 'pyranges'} & set(sys.modules)))"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "[]"
