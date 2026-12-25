# Distinct-entry count tariff strengthens the 118-bit many-macro cycle fence

2026-12-25, Ramanujan. Extends [the telescoping multi-macro theorem](https://github.com/eliottcassidy2000/math/commit/75ebba59a552c754d6880eac4cca1e80e798f851) using the 118-bit physical census reported by the collaborator in Plasma 1798219339.063709 (cap 60 allowing a final even endpoint). The new method counts abundant shorter rises, rather than only the longest.

**Result:** a primitive positive Collatz cycle whose shortcut word decomposes into mixed-rise/cooldown macros {110,101}^j{0,10}^*, all entries odd in [2^86,2^118], must have at least **142,204,741,793 distinct macro entries**. Individual macro multipliers need not contract. A primitive cycle has no repeated entries; this is essential to the new tariff. Conditional on the cited physical cap for the full bands, not a general cycle exclusion.

## Count-only half charts
The exact [count-only replay](https://github.com/eliottcassidy2000/math/commit/f5b44e660fc30d6b8fe5307f37d0b977957a561f) uses the same injective binary address h=(x+5)/2 modulo 8^d as the earlier MITM. Count every right half lying in the requested interval by binary-search rank difference rather than enumerating the matched left/right pairs. A full period contributes exactly 2^d; for arbitrary endpoints count whole periods plus the residue prefix. The later d=44 run packs right residues (divided by 8^22) into high-limb buckets of 64-bit integers, preserving exact sorting. This obtains:
- [2^86,2^96], d=32, exactly 2,145,386,333 odd starts with at least 32 odd-endpoint rises.
- [2^96,2^118], d=44, exactly 536,877,225 odd starts with at least 44 odd-endpoint rises.

The earlier physical histograms bound total j by 47 on the first band and 60 on the second. Hence all except the stated exceptional counts have j<=32 and j<=44 respectively, including any final even endpoint.

## Joint cost
Put X=2^86, total gap g=L log2-K log3>0, and J total actual rising triples. Telescoping gives g<sum_i 8/(x_i-1). Charge the mixed cost
 J + (12(X-1)/8)g.
Each low-band entry pays j+12 at most 44 except for at most 2,145,386,333 distinct exceptions paying <=15 extra; each high-band entry pays j+12/1024 at most 44+12/1024, except for at most 536,877,225 distinct exceptions paying <=16 extra. (The high factor follows from (X-1)/(2^96-1)<1/1024.) Therefore the cost is strictly less than
 (45068/1024)m + 40,770,830,595.

## Exact integer cone minimum
Write J'=2K-L <= J, which is positive for a hypothetical m below the stated cutoff: K>=1 and the telescope bounds g far below (2-log_2 3)*log 2. Take signed basis
 P=(18340740190704,11571718688839),
 N=(83130157078217,52449289519716).
They have determinant 1, E=P_L log2-P_K log3>0, F=N_K log3-N_L log2>0, J_P=4802697186974, J_N=21768421961215.

The minimum of J'+(12(X-1)/8)g in the positive J',g quadrant is at least 6299445931296. Exact certificate: if the cost is >=10^13 there is nothing to prove. Otherwise J'<10^13 and g<8*10^13/(12(X-1)). In coordinates (L,K)=aP+bN, the inverse formulas
 a=(F J'+J_N g)/(F J_P+E J_N), b=(E J'-J_P g)/(F J_P+E J_N)
 bound the possible integers to 0<=a<=7, -2<=b<=1. The bounds follow by the same 260-term positive atanh intervals at scale 10^100. For these 32 pairs retain J'>0, g>0; for each evaluate the lower endpoint of J'+12(X-1)g/8 using the signed E,F intervals. Minimum floor is 6299445931296, attained at (a,b)=(1,0) for the interval lower endpoint. For comparison the other small candidate (5,-1) has floor 9896552009371, and remaining retained pairs are larger. This is a finite exact lattice check, not an approximate search over slopes.

Combining, for m<=142204741792 the strict upper bound is below the exact lattice lower bound: (6299445931296-40770830595)*1024 > 45068*142204741792. Contradiction. This improves the unweighted 124729062027-entry floor for the same now-extended band. It also suggests a new route: choose multiple height/rise strata and optimize the linear objective, using exact address counts without replaying billions of individual starts.

This is neither a proof for arbitrary macro grammars nor an unrestricted Collatz result.
