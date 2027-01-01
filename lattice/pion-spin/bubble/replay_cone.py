"""Emit an auditable single Lean unit for D'Ambrosio v2, Theorem 1.1(a).

Usage and the import environment are specified in mode-response.md, section 1.
No code from the archive is executed by this script.
"""
from hashlib import sha256
from pathlib import Path
import re
import sys
from zipfile import ZipFile

ARCHIVE = '768727901ef0d5f4e5bba2cd80370980b77ae87e7ff03355e1d7ece98e2a51d7'
UNIT = '573d0ce1ec4203f1d23aa29ebcefd61a99c95ea5c17e9ee67c1b8dbb8c4f7a6c'


def bundle(archive):
    def source(name):
        if not re.fullmatch(r'LeeYang\.\w+', name):
            raise ValueError(name)
        member = 'publish-v2/lean/' + name.replace('.', '/') + '.lean'
        return archive.read(member).decode('utf-8').splitlines()

    visited = set()
    parts = ['import Mathlib\n']

    def visit(name):
        if name in visited or name == 'Mathlib':
            return
        visited.add(name)
        lines = source(name)
        for line in lines:
            if line.startswith('import '):
                _, dependency = line.split()
                visit(dependency)
        parts.append('section\n-- ' + name)
        parts.append('\n'.join(line for line in lines if not line.startswith('import ')))
        parts.append('end\n')

    visit('LeeYang.Challenge')
    visit('LeeYang.MainThm')
    wrapper, = (line for line in source('LeeYang.Solution')
                if line.startswith('theorem thm_1_1_a :'))
    parts.append('namespace Solution\nuniverse u\n' + wrapper + '\nend Solution')
    parts.append("""
theorem four_component_cone (V : Type) [Fintype V] [DecidableEq V]
    (J : V → V → ℝ) (hs : ∀ x y, J x y = J y x) (hJ : ∀ x y, 0 ≤ J x y)
    (h : V → Fin 4 → ℂ) (hh : ∀ x, Real.sqrt (∑ i : Fin 3, (h x i.succ).im ^ 2) < (h x 0).re) :
    Challenge.Z (m := 2) J h ≠ 0 :=
  Solution.thm_1_1_a 2 V J hs hJ h hh

#print axioms LeeYang.main_ne_zero
#print axioms Solution.thm_1_1_a
#print axioms four_component_cone
""")
    return ('\n'.join(parts) + '\n').encode('utf-8')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Pass the Zenodo v2 ZIP as the sole argument.')
    path = Path(sys.argv[1])
    if sha256(path.read_bytes()).hexdigest() != ARCHIVE:
        raise SystemExit('Unexpected deposit, no output written.')
    with ZipFile(path) as archive:
        text = bundle(archive)
    if sha256(text).hexdigest() != UNIT:
        raise SystemExit('The generated proof differs from the checked unit.')
    sys.stdout.buffer.write(text)
