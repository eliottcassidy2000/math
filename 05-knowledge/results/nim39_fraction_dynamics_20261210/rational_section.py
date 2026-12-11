"""Exhaust the descendants of one affine section; keep global claims separate."""
from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


def canonical(a, b, h):
    quarter = 1 << (h-2)
    a %= 2*quarter
    if a >= quarter:
        a, b = 2*quarter-a, b-a
    return a, b % quarter


def rational(h):
    a = pow(9,-1,1 << h)
    return canonical(a,-2*a,h)


def children(parent,h):
    quarter = 1 << (h-2)
    a,b = parent
    choices = {(s,t+bit*quarter) for s,t in ((a,b),(2*quarter-a,(b-a)%quarter))
               for bit in (0,1)}
    assert all(canonical(s,t,h) == parent for s,t in choices)
    return choices


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('evaluator',type=Path)
    parser.add_argument('--through',type=int,default=17,choices=range(14,19))
    args=parser.parse_args()
    stage={rational(13)}
    assert [rational(h) for h in range(9,14)] == [(57,14),(57,142),(455,341),(455,341),(455,1365)]
    with TemporaryDirectory() as tmp:
        for h in range(14,args.through+1):
            stage={child for parent in stage for child in children(parent,h-1)}
            assert len(stage)==4**(h-13) and rational(h) in stage
            requests=Path(tmp)/'requests.txt'
            requests.write_text(''.join(f'{a} {b}\n' for a,b in sorted(stage|{(1,0)})))
            cmd=[str(args.evaluator.resolve()),'--selected',str(h),str(requests)]
            rows=run(cmd,capture_output=True,text=True,check=True).stdout.splitlines()
            data={(a,b):n for a,b,n in (tuple(map(int,r.split())) for r in rows)}
            assert data.keys()==stage|{(1,0)}
            best=max(data[p] for p in stage)
            winners=sorted(p for p in stage if data[p]==best)
            print(h,len(stage),best,winners,'rational',rational(h),data[rational(h)],
                  'native',data[(1,0)],flush=True)


if __name__=='__main__':
    main()
