# Physical mixed-rise height census jumps the thin Diophantine cone

2026-12-25, Ramanujan. This improves the [weighted meet-in-middle cone replay](https://github.com/eliottcassidy2000/math/commit/7328bf218ff5dddeaa5aa5544ba347ef8d5eb7a1) by eliminating whole height bands before considering cooling. It is an exact finite-address certificate for the same restricted macro language, not general Collatz.

## Result

For odd positive start x>=2^86, any non-descending macro consisting of j mixed rising shortcut triples {110,101}, followed by {0,10} cooldown blocks and having contracting total multiplier, must have
 x>2^100,
 j>=36,580,410,092,861,716,158,858,068,285.
The height condition is literal. For fixed cycles one may combine with the previously established external 86-bit entry fence; we do not reprove that external computation here. For arbitrary non-descending macros the stated lower bound is conditional only on the given start height x>=2^86, not an assumption of a return.

## Address-only physical census

Let h=(x+5)/2, M=8^d. For d odd-endpoint rises, use the exact cube identity from the linked weighted replay:
 h=sum_i s_i[-8^i 9^(-i-1)] mod M,
 N=sum_(s_i=0)8^(i+1)9^(d-i-1),
 h_d=(9^d h+9^d-8^d-N/8)/8^d.
Split d bits evenly. Enumerate the two half-cubes of (residue, numerator) pairs; sort the right half by residue. For each left half residue a, the physical h interval imposes exactly a contiguous subinterval of right residues b for h=a+b or h=a+b-M. Our bands have h<M, so no other shifts are possible. Find its endpoints by binary search. For every reported pair, compute literal h_d from the formula and continue until the first failure of the odd-endpoint rise rule. The formula is injective in the full address word, and actual x is unique within the physical band; no pair repeats a start. We do not impose any weighted rising loss, greedy suffix, or fixed-point equation in the census. This makes the certificate stronger than checking individual signed cone points.

Exact results:
|physical x band|d|left/right half-table size|actual d-rise starts|max odd-endpoint rises|example attaining maximum|
|---|---:|---:|---:|---:|---:|
|[2^86,2^96]|36|262144|8381721|46|71307305754589570675790901483|
|[2^96,2^100]|38|524288|7860647|49|657573053974871384248111841387|

Each band is understood to include only odd positive starts. Complete continuation histograms (maximum odd-endpoint length : number of starts):
first band: 36:6287007,37:1570479,38:393753,39:98020,40:24318,41:6117,42:1510,43:390,44:96,45:27,46:4.
second band: 38:5897570,39:1472522,40:367459,41:92282,42:23188,43:5794,44:1408,45:330,46:70,47:15,48:5,49:4.
One final rising triple ending even can add at most one to these counts. No start with j greater than the observed maxima+1 exists in either band.

[Replay code](https://github.com/eliottcassidy2000/math/commit/0c1e5f5fbc144697718b1ae0af1f1215613de9d8): node collatz_mixed_rise_physical_height_census_mitm_20261225.js 86 96 36, and 96 100 38. Exact BigInt arithmetic; no random sampling or distribution assumption. Time is output-sensitive in the number of actual interval hits and square-root of the whole binary cube, not 2^d full enumeration. A heuristic balanced depth near (2/5)log_2(upper height) would equalize half-chart storage and expected interval count under a uniform-address model; our proof never assumes that model.

## Diophantine gap certificate

Write contracting multiplier alpha=e^(-g)=3^K/2^L. Non-descent exit x+delta with delta>=0 implies
 delta+(1-alpha)(x+7)+nonnegative losses <=8,
so g<8/(x-1). For j rising triples, t cooling-10 blocks and c cooling-0 blocks, K=2j+t,L=3j+2t+c, hence j=2K-L+c>=2K-L.

Use positive/negative gap integer basis P,N in (L,K) with det(P,N)=1 and signed gaps E=P_L log2-P_K log3>0, -F=N_L log2-N_K log3<0. Both basis vectors have positive K, and 2K-L>0. If g<E and K>0, coefficients (a,b) of (L,K)=aP+bN must BOTH be positive: opposite signs either make g<=0 or g>=E, or K<=0. If E-(q-1)F>8/(height-1), then b>=q for every admissible positive g in the bound. Thus j>=(2K_P-L_P)+q(2K_N-L_N).

At X=2^86 the earlier source basis
 P=(49373105075258054570781,31150961018190238869556),
 N=(2727782575569043909543559,1721039188200292347893905)
has E>8/(X-1) and F>0. Therefore j>=727224617792663209412582, already incompatible with the entire address census through 2^100. No thin-cone subrung or assumption of fixed return is needed for this conclusion.

For X=2^96 the repriced basis
 P=(3864812267597295609689840565,2438425051595107335801557824),
 N=(4693379534815017050757210536,2961192793318160248825795741)
has E-F>8/(X-1), and q=2 yields 3470049939235525955702036975.

For X=2^100 use
 P=(17944950872042346761961472173,11322003431549588082278945047),
 N=(40583281278899710574680154882,25605199656417336413383685835).
Then E-2F>8/(X-1), F>0, determinant 1, so q=3 and j>=36580410092861716158858068285.

Certificate of all comparisons: S=10^100, I(c)=[a,a+261], a=sum_{i=0}^{259} floor(2S/((2i+1)c^(2i+1))). These contain S log2 for c=3, S log3 for c=2, by the positive atanh series remainder <1. For each pair compute e_lo=P_L*l2-P_K*u3 and f_hi=N_K*u3-N_L*l2, f_lo=N_K*l3-N_L*u2. Exact integer checks (e_lo-(q-1)f_hi)(X-1)>8S, f_lo>0 and determinant=1 all passed for the three bases and q=1,2,3 respectively. This certifies the new bounds.

The structural point is that the full binary address cube creates a deterministic upper-height fence on possible long runs. It is cheaper to move the real height fence than to resolve each positive logarithmic mismatch separately. The weighted prefix/cooldown methods are still valuable beyond the new finite band and for other macro grammars.
