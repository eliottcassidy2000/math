"""Exact orbit and integer calculations for TRANSITIONS.md. Python standard library."""
from pathlib import Path
import runpy

path = Path(__file__).resolve().parent.parent / "moore57_eleven_20261227" / "check_gewirtz.py"
if not path.exists():
    path = Path("05-knowledge/results/moore57_eleven_20261227/check_gewirtz.py")
prior = runpy.run_path(str(path))
mul, generators, identity = prior["mul"], prior["gens"][:6], prior["I"]
group = [identity]
seen = {identity}
for g in group:
    for h in generators:
        k = mul(g, h)
        if k not in seen:
            group.append(k)
            seen.add(k)
stabilizer = [g for g in group if g[0] == 0]
hyperovals = prior["H"]
neighbors = [x for x in range(56) if not hyperovals[x] & hyperovals[0]]
u, v = neighbors[:2]
pairs = {(g[u], g[v]) for g in stabilizer}
sizes = (len(group), len(stabilizer), len(neighbors), len(pairs))
assert sizes == (20160, 360, 10, 90)
print("group, point stabilizer, neighbors, ordered pairs:", sizes)

profiles = [(t,d) for t in range(2,57) for d in range(1,t)
            if d*t <= 84 and 4*(57-t) <= 27*(d-1)]
assert profiles == [(10,8)], profiles
print("profiles (affected, minimum degree):", profiles)
