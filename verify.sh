#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

TMPBIN="$(mktemp -d)"
trap 'rm -rf "$TMPBIN"' EXIT

echo "=== [1/5] Compile & verify C++17 exact 256-bit/BigInt lattice enumerator ==="
g++ -O3 -std=c++17 -fopenmp -Wall -Wextra -Wpedantic -Werror \
    src/verify_enum_3x3x2.cpp -o "$TMPBIN/verify_enum_3x3x2"
"$TMPBIN/verify_enum_3x3x2" --selftest
"$TMPBIN/verify_enum_3x3x2" "$TMPBIN/enum_3x3x2.json" > /dev/null
diff -u data/enum_3x3x2.json "$TMPBIN/enum_3x3x2.json"
echo "BYTE_IDENTICAL_ENUM=PASS"

echo "=== [2/5] AST zero-float audit on src/verify_b3.py ==="
python3 -B - <<'PY'
import ast, pathlib
src = pathlib.Path("src/verify_b3.py").read_text(encoding="utf-8")
tree = ast.parse(src)
floats = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, (float, complex))]
divs = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div)]
asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
imports = []
for n in ast.walk(tree):
    if isinstance(n, ast.Import):
        imports.extend(a.name for a in n.names)
    elif isinstance(n, ast.ImportFrom):
        imports.append(n.module)
assert not floats and not divs and not asserts, (floats, divs, asserts)
assert set(imports) <= {"fractions", "itertools", "json", "sys"}, imports
print("AST_ZERO_FLOAT_AUDIT=PASS")
PY

echo "=== [3/5] Zero-float pure-integer/Fraction verifier & byte-identity ==="
python3 -B src/verify_b3.py --out "$TMPBIN/exact_b3_summary.json"
diff -u data/exact_b3_summary.json "$TMPBIN/exact_b3_summary.json"
echo "BYTE_IDENTICAL_EXACT=PASS"

echo "=== [4/5] Independent python-flint Arb ball-arithmetic verifier ==="
python3 -B src/certify_arb.py --out "$TMPBIN/arb_b3_summary.json"
diff -u data/arb_b3_summary.json "$TMPBIN/arb_b3_summary.json"
echo "BYTE_IDENTICAL_ARB=PASS"

echo "=== [5/5] Adversarial tamper suite (18 mutations) ==="
python3 -B src/verify_b3.py --tamper
