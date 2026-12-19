# Rule 150 spectral lane activity: exact second moments and the opposite extremum

Let (M(n)) be the nonconstant-lane count at distance (n) from the public Rule 150 singleton, with (M(0)=0). This is the coefficient multiplying high dyadic spectral levels and block-aligned shift mismatches. Combine [the exact Fibonacci mean](https://github.com/eliottcassidy2000/math/blob/b6a549aab042ff5d9435c7f3fda218d96925df6d/research/rule150-fibonacci-active-lane-exact-dyadic-sum.md) with:
* The maximum over (0\le n<2^k) is (2^{k-1}), attained only at (n=2^{k-1}), for (k\ge1).
* The second moment is ((S_k-4^k)/2^{k+1}), where (S_0,S_1,S_2=1,6,28) and (S_{k+3}=6S_{k+2}+4S_{k+1}-40S_k).
* Hence the ratio of second moment to squared mean grows exponentially in (k), at base (\eta/(2\varphi^2)\approx1.0218091), where (\eta\approx5.350262) is the Perron root solving (\eta^3-6\eta^2-4\eta+40=0).

This separates the average scale from spatial fluctuations, and complements [the cubic lower envelope](https://github.com/eliottcassidy2000/math/blob/fd0c936e00bb2b8880f7c97f663c0da3d269b42d/research/weil-rule150-minimum-active-lanes-dyadic-block.md), which involves a different cubic.

## Four quadratic counters

Use the triple ((a,b,d)=(M(n),M(n+1),D(n))) and its two child triples ((2a,d,a+b),(d,2b,a+b)). For each triple, package the four quadratic entries

    s=a²+b², u=d², p=ab, v=d(a+b).
Adding those entries over the two children gives the update

    (s,u,p,v) ↦ (4s+2u, 2s+4p, 2v, 2s+4p+2v).
Start at (n=0) with ((1,1,0,1)); after (k) binary levels the first entry is (S_k=\sum_{n<2^k}(M(n)^2+M(n+1)^2)). The total of the shifted square differences telescopes to (M(2^k)^2-M(0)^2=4^k), giving the moment. The four-counter matrix has characteristic polynomial (x(x^3-6x^2-4x+40)). Cayley–Hamilton yields the indicated recurrence from (k=1), and its (k=0) instance follows from (S_3=152). The matrix is irreducible with a self-loop, hence primitive, and both the initial state and the first-coordinate read have positive Perron projections. Its growth exceeds (4^k), so the corrected second moment grows at base (\eta/2). Dividing by the square of the known mean gives the claimed ratio.

## Unique maximum

Verify the first two scales directly. For even (n\) the activity is twice its value on the previous scale, so the induction gives equality only at (2^{k-1}). For odd (n=2m+1<2^k), use (M(n)=D(m)=M(\lfloor m/2\rfloor)+M(\lfloor m/2\rfloor+1)). Both arguments are at most (2^{k-2}). If neither is the endpoint, their sum is at most (2^{k-2}) by the two-scales-back bound; if one is the endpoint, it is at most (2^{k-2}+2^{k-3}), still strictly below (2^{k-1}). This completes the induction for (k\ge3).

This is a spatial calculation for a public additive orbit only. It does not establish fixed-center statistics for Rule 30 or cooling of the prime-input Gilbreath array.
