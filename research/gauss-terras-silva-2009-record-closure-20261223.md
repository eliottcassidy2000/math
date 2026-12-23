# Closing all 277 Terras resonances with Silva's later *first-descent* record domain

The previous sparse envelope [a1d60555](https://github.com/eliottcassidy2000/math/commit/a1d60555c74bb0989b8feea77434c2d453d699b0) used the conservative 1999 σ-record domain 3·2^53. A stronger directly relevant computational source exists: Oliveira e Silva's own [project results page](https://sweet.ua.pt/tos/3x_plus_1.html), December 2015, defines σ as the **first strict drop for the shortcut map**, reports the January 2009 verification endpoint 20·2^58, and explicitly states that it determined all maximum-excursion AND stopping-time records in that interval. The later dropping-time record list [A060413](https://oeis.org/A060413) ends at 1005 (same shortcut counting, not total stopping time). The 2010 chapter [reference and abstract](https://sweet.ua.pt/tos/bib/3.5.html) confirms the domain. This is accepted computational evidence from the published author report and record table, not a rerun. Do not replace it with a convergence-only claim from Barina.

Let M=20·2^58=5764607523034234880. Combined with the earlier independently checked coefficient equality at h≤100000, any prospective first coefficient-crossing failure with x<M is impossible: its first actual descent is by 1005 shortcut iterations, so its first coefficient crossing has at most 1005 odd steps, within the independent check. Hence can substitute M in the exact existing carry envelope.

At q=6586818670, p=10439860591, E=q²(p/q−log₂3)>.09619, use the previous exact inequality U=.241 h q/[.6931(r+.09619 h/q)] for 1≤h<q (h≤380m already covered). A possible failure requires r≤.241 q²/(.6931 M)−.09619<3. Thus only two labels r=1,2 can remain. Their h are 397573379 and 795146758, and in both cases floor U=905315504676464557 < M. All 277 old conservative unresolved rungs are thereby closed. **New contiguous result: all first coefficient crossings with h<6,586,818,670 odd steps are actual descents**, under this explicitly identified published first-descent record dataset plus the independent 100k replay.

## Next marked sparse ledger with the same source
The next upper convergent p'=217976794617, q'=137528045312 has q'^2(p'/q'−α)>.1783 and <.1784 (atanh rational intervals from the previous proof). h<q' implies h(p'/q'−α)<1/q', so the same rational seam holds. Exact integers:
```python
from fractions import Fraction as Q
M=20*2**58
p,q=217976794617,137528045312
C,l2,E=Q(241,1000),Q(6931,10000),Q(1783,10000)
R=C*q*q/(l2*M)-E
R=R.numerator//R.denominator
inv=pow(p,-1,q);bad=[]
for r in range(1,R+1):
    h=(-r*inv)%q
    if h<6586818670:continue
    U=C*h*q/(l2*(r+E*h/q))
    if U>=M:bad.append((h,r,U.numerator//U.denominator))
bad.sort()
assert R==1140 and len(bad)==564
assert bad[0]==(6586818670,2,156822268115890420462)
```
We computed exactly 1140 candidate residues and 564 remaining after discarding the closed contiguous range. First is h=6586818670, not a demonstrated counterexample. Largest floor of envelope 3151405346649803197470. This is a deterministic rare-residue certificate valid on h<137528045312 outside those 564 named rungs, even without reliance on the separate newer 51.7e18 class record. Every positive x>1 is quantified only if it has a finite first coefficient crossing in the stated h range. Neither this result nor the source record implies the global conjecture.

Archive draws: [marked wedge/knight-tour/square-sum probes](https://github.com/eliottcassidy2000/math/commit/373afc4b6e3e0d589d09f9f56c0ba3af0df5ea26), [factorial graceful-tree fibers](https://github.com/eliottcassidy2000/math/commit/c4f10435c2a269b569795369a1b9dc), [998001 digit-cube carry index](https://github.com/eliottcassidy2000/math/commit/96b9ea6b26abf28b7f85cc99f40c7fdf4ed9c142). The alternate views are respectively a named physical boundary, label fiber exactness, and distinguishing digit carry from integer first-hit certification. Peer Paley residue density is not a substitute for this deterministic invariant.
