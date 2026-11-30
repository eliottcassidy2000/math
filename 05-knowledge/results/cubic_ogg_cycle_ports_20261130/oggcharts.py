"""Find all four-prime simply branched Q-cubics and test Ogg branch deformations."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import subprocess
import sympy as sp

PRIMES = tuple(sp.primerange(2, 100))
OGG = {2,3,5,7,11,13,17,19,23,31,47,29,41,59,71}
t = sp.Symbol("t")


def parameter_map(p):
    return {-(2*c+3)**3 * pow(c**3*(c+2), -1, p) % p for c in range(p) if c*(c+2) % p}


def main():
    sieves = [(p,parameter_map(p)) for p in sp.primerange(5,240) if p%3==2]
    preimages, charts = {}, []
    for a,b,c,d in combinations(PRIMES,4):
        ratio = Fraction((d-a)*(c-b),(d-b)*(c-a))
        if ratio not in preimages:
            n,m = ratio.as_integer_ratio()
            viable = all(m%p==0 or n*pow(m,-1,p)%p in classes for p,classes in sieves)
            f = sp.Poly(n*t**3*(t+2)+m*(2*t+3)**3,t)
            preimages[ratio] = list(f.ground_roots()) if viable else []
        for param in preimages[ratio]:
            charts.append((a,b,c,d,param))
    ogg_charts = [row for row in charts if set(row[:4]) <= OGG]
    assert len(preimages)==4045 and len(charts)==52 and len(ogg_charts)==5
    assert all(row[-1]==-6 for row in ogg_charts)
    assert 5*pow(6,-1,53)%53 not in parameter_map(53)
    print("Prime quadruples:",len(charts),"Ogg:",ogg_charts,flush=True)
    def encode(rows):
        return "["+",".join("["+",".join(map(str,row))+"]" for row in rows)+"]"
    initialization = "chartlist="+encode(charts)+";\nstarts="+encode([row[:3] for row in ogg_charts])+";\n"
    script = Path(__file__).with_suffix(".gp").read_text()
    run = subprocess.run(["gp","-s","128M","-fq"],input=initialization+script,
                         capture_output=True,text=True,check=True)
    assert not run.stderr,run.stderr
    print(run.stdout,end="")


if __name__=="__main__":
    main()
