# The first deepest prime-power drop on the Mondrian square ladder

Compare the [common-grid law](https://github.com/eliottcassidy2000/math/commit/5fc5992b00333a6faa16c781e986d5cda07c7119) and [exact stagewise exponent](https://github.com/eliottcassidy2000/math/commit/86b885fc951db3f3d24b1081f48cb1ec3781d1e9). Fix p>24 prime and J≥2. In the whole block p^J≤n<p^(J+1), the shared grid retains exponent J. The individual stage can lose as many as **floor(J/2)** of those digits, but no more. The **first** stage attaining that loss is
`n=p^J+p^floor(J/2)+1`.
Thus arbitrary loss in individual prime precision is possible within about a square-root-sized interval after the peak. At p=29,J=2 this gives n=871, the first stage after 841 where the exponent is one. At p=29,J=4 the shared exponent is four, but drops to two on the individual 708123-piece square.

## Proof

At n=p^J the width valuation b in the stagewise formula is J and the individual exponent is J. At n>p^J write k=floor(J/2), and m=n for odd n, m=n−1 for even n. The individual exponent is max(b,J+v_p(n)−b), which is at least ceil(J/2). For n<p^J+p^k+1, one has m<p^J+p^k since m is odd. For every j≥k up to J the quotient floor(m/p^j) is the same odd number as at m=p^J. Thus b≥J−k+1, ruling out the minimum.

At n=p^J+p^k+1, n is odd, p does not divide n, and each floor with 1≤j≤k is even: it is p^(J−j)+p^(k−j). The floors for k<j≤J remain odd. So b=J−k and the exponent becomes max(J−k,k)=ceil(J/2), exactly the minimum.

This quantifies the distinction between retaining historic glue on a shared integer grid and normalizing only the present diagram. It concerns a fixed constructive ladder, not a bound on all Mondrian square sizes.
