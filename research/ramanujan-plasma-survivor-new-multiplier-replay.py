#!/usr/bin/env python3
"""Replay new Plasma survivor certificates from pinned source files.
Usage: python3 -I -B this_file.py /path/to/pinned/plasma/collatz/paper/checks
Does not mutate the upstream checkout or download anything.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as Q
import runpy, subprocess, sys

ROOT = Path(sys.argv[1])
SOURCE = (ROOT / "survivors.cpp").read_text()
py = runpy.run_path(str(ROOT / "survivors.py"))
py["_scalar_bounds"]()
py["_arithmetic_bounds"]()
rho=Q(59,100)
assert rho**50*(55/(1-rho)+rho/(1-rho)**2)<Q(1,10**9)
ROWS={(7,-1):12565,(7,-2):6932,(11,-1):5115,(11,-2):8054,
      (13,-1):7927,(13,-2):2430,(17,-2):3403,(19,-2):10922}

def rep(s,old,new):
    if s.count(old)!=1:
        raise ValueError("Pinned source mismatch: "+old)
    return s.replace(old,new)

def compile_run(s,args):
    with TemporaryDirectory() as td:
        src=Path(td)/"temp.cpp";exe=Path(td)/"temp"
        src.write_text(s)
        subprocess.run(["c++","-O3","-std=c++20",str(src),"-o",str(exe)],check=True)
        return [subprocess.check_output([str(exe),*map(str,a)],text=True).strip() for a in args]

prefix=SOURCE[:SOURCE.index("int main()")]
prefix=rep(prefix,"constexpr Int tau = 452751216129820177;","constexpr Int tau = 452751216129820177;\nint multiplier=5;")
prefix=rep(prefix,"Wide rem = 5;","Wide rem = multiplier;")
prefix=rep(prefix,"Int t = 5 * frac[l] / 27;","Int t = multiplier * frac[l] / 27;")
generic=prefix+r'''
int main(int argc,char** argv) {
 require(argc==3,"args: multiplier offset");
 multiplier=atoi(argv[1]); int r=atoi(argv[2]);
 prepare(); Int worst=1000000000;
 for(int j=0;j<int(cuts.size())-1;++j) worst=std::min(worst,reverse_score(cuts[j],r));
 printf("c=%d r=%d cells=%d minimum=%lld\n",multiplier,r,int(cuts.size())-1,(long long)worst);
}
'''
got=compile_run(generic,ROWS)
for (c,r),line in zip(ROWS,got):
    assert line==f"c={c} r={r} cells=1026 minimum={ROWS[c,r]}",line
    print(line)
    bound=Q(23724,10**6)/Q(631,1000)*(Q(ROWS[c,r]-100,10**6)-Q(1,10**9))/7
    assert bound>Q(12,10**6)

s=rep(SOURCE,"Wide rem = 5;","Wide rem = 7;")
s=rep(s,"Int t = 5 * frac[l] / 27;","Int t = 7 * frac[l] / 27;")
s=rep(s,"2 * (T + D + 1) : 11","2 * (T + D + 1) : 15")
s=rep(s,"for (int r = -1; r <= 0; ++r)","for (int r = 0; r <= 0; ++r)")
s=rep(s,"k < 500","k < 700")
s=rep(s,"S in 500 intervals","S in 700 intervals")
line=compile_run(s,[[]])[0]
print(line)
assert line.splitlines()[-2:]==["E(0) in 1026 intervals, minimum 11293","S in 700 intervals, minimum 11721"]
bound=Q(11721-100-6700,10**6)/Q(631,1000)*(Q(11293-100,10**6)-Q(1,10**9))/7
assert bound>Q(12,10**6)
print("All nine pairs have uniform |G| > 0.000012")
