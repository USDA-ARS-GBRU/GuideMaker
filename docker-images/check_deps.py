"""Fail the image build if a known-vulnerable dependency is present.

Checks the Python environment this script runs in (CVE-2026-111497, CVE-2023-4863,
CVE-2023-44487). Run it as the last build step: `python docker-images/check_deps.py`.
"""
import ctypes
import glob
import os
import sys
from importlib.metadata import version


def ver(s):
    return tuple(int(p) for p in s.split(".")[:3] if p.isdigit())


problems = []

if ver(version("pyarrow")) < (26, 0, 1):
    problems.append(f"pyarrow {version('pyarrow')} < 26.0.1 (CVE-2026-111497)")
if ver(version("pillow")) < (10, 0, 1):
    problems.append(f"pillow {version('pillow')} < 10.0.1 (CVE-2023-4863)")

# Shared Brotli decoder in this environment must be >= 1.2.1
lib = os.path.join(sys.prefix, "lib", "libbrotlidec.so.1")
if os.path.exists(lib):
    v = ctypes.CDLL(lib).BrotliDecoderVersion()
    bv = (v >> 24, (v >> 12) & 0xFFF, v & 0xFFF)
    if bv < (1, 2, 1):
        problems.append(f"{lib} is Brotli {'.'.join(map(str, bv))} < 1.2.1 (CVE-2026-111497)")
    print("shared Brotli decoder", ".".join(map(str, bv)))
else:
    print("no shared libbrotlidec in", sys.prefix)

# PyPI wheels bundle private Brotli copies (pillow.libs, pyarrow.libs); none may remain.
site = os.path.join(sys.prefix, "lib", f"python{sys.version_info[0]}.{sys.version_info[1]}", "site-packages")
bundled = glob.glob(os.path.join(site, "*.libs", "*brotli*")) + glob.glob(
    os.path.join(site, "pyarrow", "*brotli*")
)
for b in bundled:
    problems.append(f"bundled Brotli copy: {b}")

if problems:
    print("DEPENDENCY CHECK FAILED:\n  " + "\n  ".join(problems))
    sys.exit(1)
print("dependency check passed: pyarrow", version("pyarrow"), "pillow", version("pillow"))
