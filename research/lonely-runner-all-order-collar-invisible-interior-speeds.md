# Same complete collar profiles, different physical safe phases

For a positive speed set V write c_V(t)=min_{v∈V} ||vt||, with distance to the nearest integer. Fix an integer relation bound D≥1, any nonempty base B of distinct positive integers, and an integer q>max B. There are two families with the same base and three fast speeds that have:
1. identical relation sets on the full fixed coefficient box [-D,D], in their named coordinates;
2. identical *finite-height* safe sets in every compact rescaled collar about every j/q, eventually, uniformly for all clearance thresholds bounded away from zero;
3. different actual safe phases on an explicit interval outside those collars.

In particular a complete expansion in inverse height at any of these collars cannot identify the global safe-phase set.

## Construction

Put C=D sum_{b∈B} b. Choose positive integers K,H with 2qK>C and 2qH>Dq(2K+1)+C. For arbitrarily large M≡q mod 2q use
```
V_even = B union {M, M+2qK,     M+2qH}
V_odd  = B union {M, M+q(2K+1), M+2qH}.
```
Use the same order of coordinates. For M>D(q(2K+1)+2qH)+C a bounded zero relation must have total coefficient zero among fast speeds, by dominance of M. Next the coefficient on M+2qH must be zero, and then so must the interior-fast coefficient. The first fast coefficient is therefore zero too. Only the identical base relations remain.

## Literal collar equality

Fix R<∞ and rho_0>0. Write t=j/q+x/M, |x|≤R. Since both interior offsets and the two extreme offsets are multiples of q, all terms h·j/q are integers and can be removed before comparing their fast phases. The resulting real phases M t+h x/M lie between those of the shared two extremes, whose separation is at most 2qH R/M. If this is less than 2rho_0, then whenever the two extreme phases are both at clearance ≥rho≥rho_0 they must be in the *same* interval [k+rho,k+1−rho]: two distinct such intervals are separated by at least 2rho. Every interior phase is therefore also safe, and if either extreme fails both speed sets fail. The base is common. This proves exact equality of indicators, for all j simultaneously. For rho>1/2 both sets are empty.

## Physical separation and a witness interval

At t*=1/(2q), the common extremes and the even interior have phase 1/2. The odd interior has phase zero. The base has clearance at least 1/(2q), since all its speeds lie in 1,...,q−1. Thus the two clearance values are at least 1/(2q) and exactly 0 respectively. At threshold 1/(4q), this difference persists on the interval |t−t*|≤1/[8q(M+2qH)] by the Lipschitz bound for the individual clearances. This explicitly separates the physical safe sets, not necessarily their global integrals or their maxima.

For instance B={1,2,3}, q=12, D=3, K=2, H=10 and M=10020 give interior offsets 48 and 60, with shared outer offset 240. Direct integer-grid checks at 564 collar locations on denominator 240000, for four thresholds (1/48,1/36,1/24,1/20), agreed in all 2256 comparisons. The probe has clearances 1/24 and 0. The proof is about a circle interval inclusion, not a claim about the unrestricted Lonely Runner conjecture.