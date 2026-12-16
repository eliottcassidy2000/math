# Which wheel-repair words actually occur through twenty million?

Sieve all 1,270,605 primes from 5 through 20,000,000. Let g_i=(p_(i+1)−p_i)/2 and a_i=|g_(i+1)−g_i|. Count occurrences of the first four excluded mod-three words, including reversal and letter-swap (a word orbit is a set, not a multiset).

| First excluded word, by wheel | Mod-three word occurrences | Occurrences with all a_i in one residue |
| --- | ---: | ---: |
| 15 (12 vertices) | 2,938 | 15 |
| 105 (19 vertices) | 26 | 0 |
| 1155 (27 vertices) | 0 | 0 |
| 15015 (35 vertices) | 0 | 0 |

The 35-vertex representative is from the [wheel-13 exclusion](https://github.com/eliottcassidy2000/math/blob/930299e7f3602ccb0f025fd83e0e6656a02ebff8/research/littlewood-gilbreath-wheel13-first-exclusion-35.md).

For the 12-vertex word, the 15 common-residue occurrences split 13 in residue 1 and two in residue 2. Their minimum observed defect counts (where a_i exceeds its representative c) are four in residue 1, at 15,784,243, and seven in residue 2, at 14,203,249. Their smallest observed half-gap caps are 8 and 19, attained at 12,370,607 (six defects) and 5,182,777 (eight defects). These minima are different objectives, even within the same list of genuine occurrences. The earlier wheel models can realize the 12-vertex word with just one defect at caps 5 and 8 respectively, but the known witnesses are not consecutive primes.

For comparison across all words, the longest first-difference runs of residues 0/1/2 in this prefix are 13/20/13. At half-gap cap 8 they are 7/14/9; at cap 13 they are 11/17/12. The unbounded-height residue-1 witness begins at 3,813,773; one of its interior starts, 3,813,847, lies in the first excluded 12-vertex word orbit. Lengths here count first differences (a length-L run occupies L+2 prime vertices). Thus the numbers are not directly the vertex-length metrics of the [wheel-17 theorem](https://github.com/eliottcassidy2000/math/blob/46f2a99a000c81c703b6811e2ea9a0547c18483e/research/gilbreath-common-residue-wheel17-thresholds-and-linear-prime-fence.md), and are not uniform upper bounds on primes.

Exact replay:
```python
N=20_000_000
a=bytearray(N+1)
for i in range(2, 1+int(N**.5)):
    if not a[i]:
        a[i*i:N+1:i]=b'\x01'*(1+(N-i*i)//i)
p=[i for i in range(5,N+1,2) if not a[i]]
g=[(v-u)//2 for u,v in zip(p,p[1:])]
s=''.join(str(i%3) for i in p)
for w in ('121212122112','1121212112122112122','121121211221122112121122121','11221212121212212212112211212121121'):
    t=w.translate(str.maketrans('12','21'))
    n=0; out=[]
    for z in {w,t,w[::-1],t[::-1]}:
        i=s.find(z)
        while i!=-1:
            n+=1
            a0=g[i:i+len(z)-1]
            d=[abs(v-u) for u,v in zip(a0,a0[1:])]
            c=d[0]%3
            if all(z%3==c for z in d):
                out.append((p[i],c,max(a0),sum(z>c for z in d)))
            i=s.find(z,i+1)
    print(len(w),n,sorted(out))
for B in (8,13,N):
    best=[(0,0)]*3
    last=-1
    for i,(u,v) in enumerate(zip(g,g[1:])):
        c=abs(v-u)%3
        if max(u,v)>B:
            last=-1
            continue
        d=d+1 if last==c else 1
        last=c
        if d>best[c][0]:
            best[c]=(d,p[i+1-d])
    print(B,best)
```

The [common-residue atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-rail-lists-and-common-residue-guards.md) insists on measuring all the differences at the same word occurrence. The [large-modulus finite-palette principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-prime-large-modulus-run-no-height-cap.md) guides the cap split but its large-modulus theorem cannot be substituted for a fixed-modulus claim. The [odd modular margin](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-prime-coarse-sweeps-and-odd-modular-margin.md) separates control of local comparisons from a deduction about the whole run. The finite prime computation closes none of the uniform targets.
