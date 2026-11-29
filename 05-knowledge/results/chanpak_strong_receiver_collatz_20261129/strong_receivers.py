"""Select a strong receiver with the requested cycle residue and compute both endpoint heights."""
from collections import Counter
from functools import cache
from itertools import permutations
from math import comb, factorial, gcd
from pathlib import Path
import sys

from strong_cyclic import E, cases, cyclic_w, direct, image, partitions, slots

OLD = Path(__file__).resolve().parent.parent / "chanpak_1755_schoenfeld_torsion_20261129"
sys.path.insert(0,str(OLD))
from fork_packings import cycles
from fork_modules import covers, ideal
from join_receivers import reaches_all


def small_profiles():
    source = Path(__file__).resolve().parents[3]/"session212"/"cycle-levels"
    profiles = {((1,1),):(0,)}
    for n in range(4,7):
        for line in (source/f"classes{n}.rows").read_text().splitlines():
            rows = tuple(map(int,line.split()))
            converse = tuple(row ^ ((1<<n)-1) ^ (1<<i) for i,row in enumerate(rows))
            if not reaches_all(rows) or not reaches_all(converse) or ideal(covers(rows))!=1:
                continue
            counts = cycles(rows)
            @cache
            def pack(mask):
                if not mask:
                    return {0:1}
                first = mask & -mask
                result = Counter({j+1:v for j,v in pack(mask^first).items()})
                sub = mask
                while sub:
                    if sub & first and counts[sub]:
                        for j,v in pack(mask^sub).items():
                            result[j+1] += 2*counts[sub]*v
                    sub = (sub-1)&mask
                return result
            coeff = tuple(sorted(pack((1<<n)-1).items()))
            profiles.setdefault(coeff,rows)
    return profiles


@cache
def expanded(a,b,c,poly):
    seed_n = poly[-1][0]
    values = [0]*6
    count = 0
    for d,w in poly:
        widths = tuple(sorted((a,b,c-seed_n+d)))
        count += w*direct(*widths)
        for r,v in enumerate(cyclic_w(*widths)):
            values[r] += w*v
    return count,tuple(values)


def primitive(values):
    # A gcd of one on this prefix already certifies the unrestricted uniform-context ideal.
    prefix=[]
    for r in range(1,7):
        f=sum((-1)**(r-i)*comb(r,i)*values[i-1] for i in range(1,r+1))
        prefix.append(f*factorial(r-1))
    return gcd(*prefix)==1


def main():
    profiles = small_profiles()
    matching = set()
    total = 0
    best = None
    for key,n,sign,residue,modulus,forms in cases():
        if not residue:
            continue
        for widths in partitions(n):
            if min(widths)<3:
                continue
            for a,b,c in sorted(set(permutations(widths))):
                if a>b: continue
                for poly,rows in profiles.items():
                    if poly[-1][0] > c: continue
                    ham,values = expanded(a,b,c,poly)
                    if ham%modulus!=residue or not primitive(values):
                        continue
                    matching.add((key,n,sign))
                    total+=1
                    heights=tuple(sum(x*y for x,y in zip(form,values)) for form in forms)
                    gap=max(abs(x-y) for x,y in zip(heights,(E-sign,E+sign)))
                    record=gap,key,n,sign,residue,modulus,(a,b,c),rows,ham,heights
                    if best is None or record<best:
                        best=record
    print('forced cases with an explicit receiver:',len(matching),'qualifying presentations:',total)
    print('best of these presentations:',best)
    assert len(matching)==15 and best[0]>0


if __name__=='__main__':
    main()
