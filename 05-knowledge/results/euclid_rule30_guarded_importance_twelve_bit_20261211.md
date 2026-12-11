# Rule 30: a twelve-bit guarded importance witness

December 11, 2026. This extends [Shannon's exact importance dual and ten-bit witness](https://github.com/eliottcassidy2000/math/blob/869ca84651c7fda13b9ef7eb7ac84bdd05d2f879/05-knowledge/results/shannon_rule30_importance_certificate_tensor_dual_20261211.md). The lower exponential base for the **importance-moment certificate**, allowing arbitrary correlated proposals, rises from 5.8708 to **5.87999**. This is not a lower bound for arbitrary estimators or a result on Rule 30's center column. The two-state proposal upper base remains about 5.937749724.

For block width d, pin only the final *actual* bit to zero. Keep every candidate word v. With mask = 2^d−1 and z = x & (mask XOR v), the squared-moment matrix entry is zero if z & ~((x XOR v) >> 1) is nonzero, and otherwise is 2^(popcount(mask XOR v)+popcount(z)). Indeed candidate ones contribute 1, candidate zeros at actual zeros contribute 2, and candidate zeros at actual ones contribute 4 if the following bits disagree, otherwise 0. Pinning the final actual bit makes its factor independent of the following block, so the restricted matrix is the exact tensor product for concatenated blocks. The proposal is not restricted to a product.

Given weights w summing to W, put A(v)=Σ_x w(x) M(x,v). For any proposal q, average its row-moment bound over w/W, then use Cauchy–Schwarz:
    
    max_x Σ_v M(x,v)/q(v) ≥ Σ_v (A(v)/W)/q(v) ≥ (Σ_v √(A(v)/W))².

Taking the product of the actual mixtures across k full blocks raises the right side to the kth power, even if q is correlated. For a remainder use the all-zero actual word; its factor is at least 1, so at arbitrary length n the twelve-bit witness gives >5.87999^(12 floor(n/12)) when there is a full block. In particular the base is an asymptotic obstruction for all proposals.

At width 12 the mixture has 104 words and integer weights summing to 10^8. With D=10^8, its downward-rounded root sum S=Σ_v isqrt(floor(D² A(v)/W)) is 4132980532218. The integer comparison S²(10^5)^12 > D²(587999)^12 certifies the base. For comparison the same search gives independently verified bases 5.87570 at width 11 and 5.87875 at width 13. The latter used fewer search iterations and does not order the optima. The numerical search simply used conditional gradients on the concave sum of square roots and then rounded the mixture. Nothing in the proof depends on the search converging or on numerical arithmetic.

## Exact standard-library replay (Python 3.10+)

```python
from math import isqrt
W = D = 10**8
rows = [
    (11, 1697572957845, 587570, [[0,44605469],[3,2793681],[7,4551213],[14,553450],[15,4601809],[27,807910],[30,2971816],[31,1797341],[55,685072],[59,1334185],[61,1125077],[62,1392575],[63,1885291],[95,846816],[111,742747],[119,999805],[121,140751],[123,1442081],[125,1224626],[126,834440],[127,2469646],[191,765797],[223,671480],[237,189767],[238,82394],[239,633145],[243,242834],[245,141519],[247,985992],[249,367433],[251,1021132],[253,901295],[254,492382],[255,1800564],[447,566155],[475,102656],[477,137172],[479,517806],[487,318479],[491,178544],[493,268907],[494,227150],[495,508413],[499,256558],[502,329823],[503,492154],[505,464942],[507,744723],[509,529616],[510,400233],[511,1272094],[943,147899],[951,144055],[955,137870],[957,148847],[959,418896],[983,171096],[987,204618],[989,225723],[990,64737],[991,398455],[999,52205],[1003,242626],[1005,233281],[1006,240206],[1007,393499],[1011,122344],[1013,174167],[1014,161008],[1015,515195],[1017,212950],[1019,590145],[1021,441219],[1022,262697],[1023,879302]]),
    (12, 4132980532218, 587999, [[0,45687670],[7,2764906],[15,3478585],[27,908180],[29,486703],[30,1015957],[31,2233659],[55,744055],[59,1351899],[61,1118625],[62,678246],[63,1777255],[95,921527],[111,711833],[119,1062765],[123,1398449],[125,1343973],[126,344573],[127,1459716],[191,764232],[223,684821],[237,100953],[238,266116],[239,680760],[243,469787],[245,203122],[246,181064],[247,1010175],[251,968880],[253,1213127],[255,2001706],[383,630816],[447,571025],[475,213002],[477,190863],[479,549815],[487,357847],[491,226221],[493,299851],[494,119826],[495,688511],[499,192714],[502,195634],[503,529179],[505,560965],[507,802282],[509,494615],[510,269298],[511,1256416],[895,459528],[943,192486],[951,156219],[955,148452],[957,205086],[959,428385],[983,201083],[987,255250],[989,194753],[990,132114],[991,418010],[999,111572],[1003,275098],[1005,299972],[1006,92261],[1007,517926],[1011,84632],[1013,322578],[1015,563050],[1019,632992],[1021,427598],[1022,494568],[1023,691521],[1903,159972],[1911,147471],[1915,162573],[1917,52581],[1919,335898],[1967,157354],[1975,160910],[1977,47361],[1979,179408],[1981,167540],[1983,319202],[1995,70004],[1998,79783],[2007,156691],[2009,64337],[2011,237580],[2013,242167],[2015,379366],[2022,81989],[2023,145409],[2027,134525],[2029,251945],[2030,65194],[2031,383986],[2035,198381],[2037,233653],[2038,79650],[2039,319700],[2043,367344],[2045,310495],[2046,330431],[2047,489767]]),
    (13, 10008142516201, 587875, [[0,59701191],[63,1281235],[95,1021058],[111,753016],[119,714463],[125,1093317],[127,855820],[191,1011520],[223,858111],[239,835440],[247,832022],[251,765063],[253,1089560],[255,632343],[383,824436],[447,749090],[479,736946],[495,727962],[503,707241],[507,753294],[509,675246],[511,1109804],[767,643118],[879,275053],[887,262269],[891,237425],[895,585659],[943,259166],[951,216064],[955,215850],[957,291534],[959,564703],[983,296639],[987,258484],[989,243484],[991,561958],[1003,217432],[1005,315432],[1007,555081],[1013,297759],[1015,561576],[1019,563442],[1021,484583],[1023,798815],[1791,458992],[1887,234001],[1903,231594],[1911,220078],[1915,235918],[1917,222307],[1919,434461],[1967,219689],[1975,236054],[1979,191549],[1981,251464],[1983,421907],[2007,218735],[2011,247722],[2013,212114],[2015,420173],[2027,184226],[2029,275178],[2031,415177],[2037,227487],[2039,426123],[2043,409516],[2045,353493],[2047,569020],[3807,190402],[3823,187627],[3831,190149],[3835,189194],[3839,332747],[3935,178470],[3951,183523],[3959,169413],[3963,188410],[3965,168825],[3967,316594],[4015,168320],[4023,191565],[4027,175258],[4029,171388],[4031,310753],[4055,168172],[4059,199914],[4061,163328],[4063,309294],[4075,144327],[4077,206609],[4079,312128],[4085,173916],[4087,309609],[4091,295087],[4093,252218],[4095,402078]]),
]
for d, expected, b, weights in rows:
    assert sum(w for x,w in weights) == W
    assert len({x for x,w in weights}) == len(weights)
    assert all(0 <= x < 2**(d-1) and w > 0 for x,w in weights)
    mask = (1 << d) - 1
    S = 0
    for v in range(mask + 1):
        zeros = mask ^ v
        a = 0
        for x,w in weights:
            z = x & zeros
            if not (z & ~((x ^ v) >> 1)):
                a += w << z.bit_count()
        a <<= zeros.bit_count()
        S += isqrt(D*D*a//W)
    assert S == expected
    assert S*S*100000**d > D*D*b**d
    print(d, len(weights), S, b)
```
