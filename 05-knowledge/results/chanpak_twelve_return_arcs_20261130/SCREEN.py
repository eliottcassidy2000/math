"""Replay the exact twelve-exterior endpoint exclusion. Requires nauty, C++20, NumPy."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
import json
from math import comb, factorial, isqrt
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PERFECT = 2**60 * (2**61-1)
MAXIMA = [1, 1, 1, 3, 5, 15, 45, 189, 661, 3357, 15745, 95095]
for n in (12, 13):
    MAXIMA.append(min(comb(n, i)*MAXIMA[i]*MAXIMA[n-i] for i in range(1,n)))

PATHMAX = {}
for line in (HERE/'PATHMAX.txt').read_text().splitlines():
    n, upper, classes, end, cross = map(int, line.split())
    PATHMAX[n, upper] = end, cross

WORDMAX = {}
for line in (HERE/'WORDS.txt').read_text().splitlines():
    n, word, defect, count = map(int, line.split())
    WORDMAX[n, word, defect] = count


def atom(u, l, kind):
    """Maximum or upper bound for one path segment on prescribed colours."""
    n = u+l
    if n == 0:
        return int(kind != 'D')
    if 2 <= n <= 8:
        if kind == 'D':
            return PATHMAX[n,u][1]
        return PATHMAX[n,u if kind=='A' else l][0]
    if kind == 'D':
        return min(MAXIMA[n], u*l*MAXIMA[n-2]) if n>=2 else 0
    return min(MAXIMA[n], (u if kind=='A' else l)*MAXIMA[n-1])


@cache
def covers(u, l, segments):
    if not segments:
        return int(u==0 and l==0)
    return sum(comb(u,i)*comb(l,j)*atom(i,j,segments[0])*covers(u-i,l-j,segments[1:])
               for i in range(u+1) for j in range(l+1))


def caps(u):
    return [0,min(MAXIMA[13],covers(u,12-u,'AZ'))] + [
        covers(u,12-u,'A'+'D'*(k-1)+'Z')//factorial(k-1) for k in range(2,u+2)]


@cache
def stirling(n,k):
    if not n or not k or k>n:
        return int(n==k)
    return k*stirling(n-1,k)+stirling(n-1,k-1)


@cache
def chunk(n, word, defect):
    """Maximum fraction of labelled orders; defect=-1 frees the eligible gaps."""
    if n <= 1:
        return Fraction(1)
    if n <= 7:
        u = word.bit_count()
        return Fraction(WORDMAX[n,word,defect],factorial(u)*factorial(n-u))
    return min(chunk(i,word%(1<<i),-1 if defect<0 else defect%(1<<(i-1))) *
               chunk(n-i,word>>i,-1 if defect<0 else defect>>i)
               for i in range(1,8))


def generators(u):
    """For each word type, its shared mass cap and capped binomial columns."""
    groups = {}
    for positions in combinations(range(12),u):
        word = sum(1<<j for j in positions)
        eligible = word & ~(word>>1) & 2047
        internal = eligible.bit_count()
        slots = internal + (1-(word&1)) + (word>>11)
        group = groups.setdefault((slots,internal),[0,Counter()])
        scale = factorial(u)*factorial(12-u)
        group[0] += int(scale*chunk(12,word,-1))
        subset = eligible
        while True:
            group[1][subset.bit_count()] += int(scale*chunk(12,word,subset))
            if not subset:
                break
            subset = (subset-1)&eligible
    result=[]
    for (g,_),(mass,limits) in groups.items():
        result.append((mass,[(tuple(comb(g-r,k-r) if r<=k<=g else 0
                                    for k in range(u+2)),limit) for r,limit in limits.items()]))
    return result


def dual_bounds(u):
    directions = json.loads((HERE/'DIRECTIONS.json').read_text())[str(u)]
    groups = generators(u)
    for z in directions:
        bound = -z[0]*(MAXIMA[12] if z[0]<0 else 1)
        for mass, columns in groups:
            prices = sorted(((sum(a*b for a,b in zip(z,v)),cap) for v,cap in columns),reverse=True)
            for value,cap in prices:
                if value <= 0:
                    break
                take = min(mass,cap)
                bound += value*take
                mass -= take
        yield z,bound


def integer_rows(work,u):
    import numpy as np
    envelope = [tuple(map(int,l.split())) for l in
                (HERE/'RETURN-ranges.txt').read_text().splitlines()[1:]]
    if u == 5:
        envelope = [(0,0,3,35280)]
    limit = caps(u)
    checks = list(dual_bounds(u))
    directions = np.array([z for z,_ in checks],dtype=np.int64)
    bounds = np.array([b for _,b in checks],dtype=np.int64)
    rows=[]
    for w in range(39 if u==5 else 37,48 if u==5 else 51):
        weights = [0]+[factorial(k)*factorial(k-1)*stirling(w,k) for k in range(1,8)]
        low = sum(weights[1:6])
        high = sum(weights[k]*limit[k] for k in range(1,6))
        jobs = []
        for b7,_,min6,max6 in envelope:
            rem = PERFECT-1-b7*weights[7]
            start = max(1,min6,(rem-high+weights[6]-1)//weights[6])
            stop = min(max6,(rem-low)//weights[6])
            for b6 in range(start,stop+1):
                if u==6 and b7==0 and all(b6%p for p in range(2,isqrt(b6)+1)):
                    continue
                jobs.append(f'{b7} {b6} {rem-b6*weights[6]}')
        if not jobs:
            print(f'{u}+{12-u} width {w}: 0 integral rows',flush=True)
            continue
        if high >= 2**127:
            raise ArithmeticError('integer recursion outside the native exact range')
        header = [f'{limit[k]} {weights[k]}' for k in range(1,6)]
        data = subprocess.check_output([work/'integer'],input='\n'.join(header+jobs)+'\n',text=True)
        raw = [list(map(int,line.split())) for line in data.splitlines()]
        retained=[]
        if raw:
            levels = np.array(raw,dtype=np.int64)[:,:u+1]*[factorial(k) for k in range(u+1)]
            if max(sum(abs(z[i+1])*int(levels[:,i].max()+2) for i in range(u+1))
                   for z,_ in checks) >= 2**63:
                raise ArithmeticError('support functional outside the exact integer range')
            values = levels @ directions[:,1:].T
            minus_ok = (values<=bounds).all(axis=1)
            plus_ok = (values+2*directions[:,1]<=bounds).all(axis=1)
            for index,row in enumerate(raw):
                if minus_ok[index] or plus_ok[index]:
                    retained.append([w]+row)
        print(f'{u}+{12-u} width {w}: {len(raw)} integral rows, {len(retained)} after word test',flush=True)
        rows.extend(retained)
    return rows


def compile_source(work,source,output,flags=()):
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++20',HERE/source,
                    *flags,'-o',work/output],check=True)


def replay(work):
    work.mkdir(parents=True,exist_ok=True)
    for source,name in [('INTEGER.cpp','integer'),('HALF.cpp','half'),('RETURN.cpp','cofactors'),
                        ('PATHMAX.cpp','pathmax'),('WORDS.cpp','words')]:
        compile_source(work,source,name)
    for name,filename,last in [('pathmax','PATHMAX.txt',8),('words','WORDS.txt',7)]:
        result=[]
        for n in range(2,last+1):
            classes=subprocess.check_output(['gentourng','-q',str(n)])
            result.append(subprocess.check_output([work/name,str(n)],input=classes))
        if b''.join(result)!=(HERE/filename).read_bytes():
            raise ValueError(filename)
    (work/'six').write_bytes(subprocess.check_output(['gentourng','-q','6']))
    nauty = Path(shutil.which('gentourng')).resolve().parent.parent
    compile_source(work,'FILTER-endpoint.cpp','finish',
                   [f'-I{nauty}/include',f'-L{nauty}/lib','-lnauty'])
    for u in (5,6):
        graphs=work/f'graphs-{u}'
        with graphs.open('wb') as output:
            subprocess.run(['genbg','-q',str(u),str(12-u)],stdout=output,check=True)
        if u==6:
            with graphs.open('rb') as stream:
                ranges=subprocess.check_output([work/'cofactors'],stdin=stream)
            if ranges!=(HERE/'RETURN-ranges.txt').read_bytes():
                raise ValueError('balanced cofactor ranges')
        rows=integer_rows(work,u)
        rowfile=work/f'rows-{u}'
        rowfile.write_text(''.join(' '.join(map(str,r))+'\n' for r in rows))
        signed=work/f'signed-{u}'
        with graphs.open('rb') as stream,signed.open('wb') as out:
            subprocess.run([work/'half',str(u),work/'six',rowfile],stdin=stream,stdout=out,check=True)
        lines=signed.read_text().splitlines()
        expected=(138,9) if u==5 else (2,673)
        if (len(lines),len(rows))!=expected:
            raise ValueError((u,len(lines),len(rows)))
        # IDs depend on enumeration order. The surviving rows and equations do not.
        survivor={tuple(rows[int(line.split()[0])]) for line in lines}
        print(f'{u}+{12-u}: {len(lines)} signed graph/row pairs, surviving vectors {survivor}',flush=True)
        exact=work/f'physical-{u}'
        with exact.open('wb') as out:
            subprocess.run([sys.executable,'-B',HERE/'FILTER-cofactors.py',str(u),
                            rowfile,signed,'attained'],stdout=out,check=True)
        words={l.split()[1] for l in exact.read_text().splitlines()}
        if u==5:
            if words!={'K?BFfQw}Fo^?','K?Befaw}Fo^?'}:
                raise ValueError(words)
            subprocess.run([work/'finish',rowfile,exact],check=True)
        elif words:
            raise ValueError(words)
    print('Both individual endpoints excluded for every twelve-exterior cut.',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,help='keep intermediate tables and graph survivors in this directory')
    options=parser.parse_args()
    if options.work:
        replay(options.work.resolve())
    else:
        with tempfile.TemporaryDirectory() as scratch:
            replay(Path(scratch))
