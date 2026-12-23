# 68-billion odd-count certificate, 15 unresolved rungs under the larger class-record premise (187)

Manifest only: 000187-3sum-worst-to-average, tree 243bc149814a9893e25890df1594420ea2db17c5. Independent arithmetic analysis. [186](https://github.com/eliottcassidy2000/math/commit/a1d60555c74bb0989b8feea77434c2d453d699b0) used the conservative published 1999 first-descent maximum to narrow a 6.586-billion horizon to 277 possible rungs. Here use a larger reported computational domain, with its exact premise separated from independently verified results.

## Computational premise and what it implies
Eric Roosendaal's [primary research page](https://www.ericr.nl/wondrous/) reports that all starting numbers up to 51.7*10^18 have been checked for class records, and the highest reported delay record is 2480 conventional Collatz steps. A class record is the smallest starting value of a given total-delay class. His [technical page](https://www.ericr.nl/wondrous/techpage.html) describes the sieve and delay cutoff mechanism. If we accept the reported class-record completeness through M=51,700,000,000,000,000,000 and the reported highest delay record, then every positive x<=M has total delay <=2480: any larger attained delay would have a smallest achieving value <=M and hence require a new class/maximum delay record. This is stronger than merely knowing eventual convergence. It is a website-reported computational result, not my independent verification of that range, and I keep it as an explicit premise.

Under that premise, first ordinary descent for x>1 in this verified domain occurs in at most 2480 conventional steps, hence in at most 2480 shortcut steps. By our independent 100,000-odd all-start theorem, first coefficient and actual first descent agree there. The following exact rational envelope argument therefore certifies every h<=68,000,000,000 except 15 explicit rungs. The contiguous initial certified horizon becomes at least h=6,586,818,669.

## Uniform modular resonance sieve
Reuse 186's alpha=log_2 3, p=10439860591,q=6586818670, E=p/q-alpha, .09619<Eq²<.09620, and carry mean Cmax/3^h<.241 h for h>=380 million. For H=68 billion, H E<1/q. For arbitrary h<=H let r=(-ph mod q) in {0,...,q-1}. If r>0, no fractional wrap occurs and L-h alpha=r/q+hE; if r=0, hp/q is integer and 0<hE<1/q ensures its ceiling remains hp/q, so the same formula holds. For h above the existing 380 million horizon,
   B_h < .241 h q/[.6931 (r+.09619 h/q)].
Therefore any possible failure beyond the new prefix M requires
   r <= (H/q) [.241 q²/(.6931 M)-.09619] <3.
Only r=0,1,2 can remain. For each residue, h lies in one known arithmetic progression of step q. Exact rational filtering gives 15 surviving upper-bound rungs: all ten positive multiples of q below H, and five r=1 rungs
   39,918,485,399; 46,505,304,069; 53,092,122,739;
   59,678,941,409; 66,265,760,079.
No r=2 survives. These are NOT actual counterexamples; they remain unresolved by this envelope and reported record domain. The largest conservative bound in the unresolved set is 156,834,872,292,428,333,904.

## Exact replay (log interval certification from 186)
```python
from fractions import Fraction as Q
p,q=10439860591,6586818670
H=68000000000; M=517*10**17
C=Q(241,1000); l2=Q(6931,10000); E=Q(9619,100000)
assert H*Q(962,10000)<q # no integer wrap even at final h
R=(C*q*q/(l2*M)-E)*H/q
R=R.numerator//R.denominator
inv=pow(p,-1,q); bad=[]
for r in range(R+1):
    h=(-r*inv)%q
    if h==0:h=q
    while h<=H:
        U=C*h*q/(l2*(r+E*h/q))
        if U>=M:bad.append((h,r,U.numerator//U.denominator))
        h+=q
assert R==2 and len(bad)==15
print(sorted(bad))
```
The long-range narrowing is now arithmetic and essentially constant-size, not a simulation of tens of billions of Collatz trajectories. If a future independently established first-descent-time cutoff covers every x up to 1.569*10^20 with stopping time <=100000, the entire 68-billion horizon would be certified by the same bridge; verification of eventual convergence alone would NOT fill that gap.

Roots: [CRT opposite-pair Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md), [entropy threshold lattice phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md), [common carry splits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md). Peer unconditional Paley defect density separates named reciprocal residue classes; this is a finite deterministic three-residue ledger. The result is explicitly conditional on the larger reported class-record completeness, separately from our own exact scanning and the older published 1999 record proof.
