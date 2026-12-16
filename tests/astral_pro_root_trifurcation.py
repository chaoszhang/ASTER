"""Run with python3 tests/astral_pro_root_trifurcation.py bin/astral-pro3."""
from itertools import permutations
from pathlib import Path
import re
import subprocess
import sys
import tempfile

binary = Path(sys.argv[1]).resolve()


def run(trees, *options):
    genes.write_text(''.join(t + '\n' for t in trees))
    p = subprocess.run([str(binary), '-i', str(genes), '-o', str(out),
                        '-t', '1', '--seed', '233', *options],
                       text=True, capture_output=True, check=True)
    return out.read_text(), p.stderr


with tempfile.TemporaryDirectory() as directory:
    genes, out = Path(directory)/'genes', Path(directory)/'out'
    # Exercise all child orders and many random insertion positions.
    trees = ['(' + ','.join(order) + ');'
             for order in permutations(['O:1', 'C:2', '(A:3,B:4):5'])] * 50
    tagged, _ = run(trees, '-T')
    assert len(tagged.splitlines()) == len(trees)
    for tree in tagged.splitlines():
        assert ')D' not in tree, tree
        # The inserted join has zero length. Rerooting preserves total SU.
        assert sum(map(float, re.findall(r':([0-9.]+)', tree))) == 15, tree

    # No topology constraint. Dropping enough trifurcated AB trees reverses
    # the majority against the binary-rooted AC trees.
    ab = '(O:1,C:1,(A:1,B:1):1);'
    ac = '(O:1,(B:1,(A:1,C:1):1):0);'
    inferred, log = run([ab]*100 + [ac]*90, '--root', 'O')
    assert re.search(r'#EqQuartets: 190\b', log), log
    assert re.search(r'\bScore: 100\b', log), log
    assert re.search(r'\((?:A:[^,()]+,B:[^,()]+|B:[^,()]+,A:[^,()]+)\)', inferred), inferred

    # Preserve true duplication tags and nested unresolved vertices.
    for case in ['(O:1,C:1,(A:1,A:1):1);', '(O:1,C:1,(A:1,B:1,E:1):1);']:
        tagged, _ = run([case]*30, '-T')
        assert all(')D' in t for t in tagged.splitlines()), tagged
print('ASTRAL-Pro root trifurcation checks passed')
