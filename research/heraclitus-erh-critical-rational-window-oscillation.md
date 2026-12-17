# Actual oscillation at the critical rational split-prime window

The [source residue pass](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fc282d7986c0d0503ccea5c30f7ca72232644f98/research/heraclitus-erh-split-prime-sharp-window-from-residue.md) identifies unit limiting mass at B/A=e^n. The [analytic-germ continuation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a087f2b9c9761d1f28473172b98922d4a2c3ca0/research/erh-split-prime-window-logarithmic-error-from-local-analyticity.md) controls the error but cannot force its sign with the germ alone. Over Q the *actual* critical window lies strictly above 1 and strictly below 1 at arbitrarily large endpoints. The proof imports a genuine prime oscillation theorem and a dilation telescoping identity. It does not assume RH for this conclusion.

## The transfer

For fixed b>1 and real X>1 define

    E(X) = sum_{p<=X} 1/p - log log X - B_1,
    D_b(X) = sum_{X<p<=X^b} 1/p - log b
           = E(X^b) - E(X).

Here B_1 is the Meissel–Mertens constant. If E tends to zero and w(X)=1/(sqrt(X) log X), then

    E(X) = -lim_{J->infinity} sum_{j=0}^{J-1} D_b(X^(b^j)),
    sum_{j>=0} w(X^(b^j)) <= w(X)/(1-X^(-(b-1)/2)).

For the latter use b^j>=1+j(b-1) and log(X^(b^j))>=log X. If D_b(Y)>=-C w(Y) for every sufficiently large Y, telescoping bounds E(X) above by C times this sum, and similarly an upper bound on D_b forces a lower bound on E. [Lay's Theorem 1, case i=2](https://arxiv.org/abs/1505.03589) gives limsup E/w=+infinity, liminf E/w=-infinity, unconditionally. Its input is [Diamond–Pintz, Theorem 1.1](https://www.numdam.org/articles/10.5802/jtnb.687/): log the prime product and remove the tail of the summable terms of order p^(-2) and higher. Thus

    limsup D_b(X)/w(X)=+infinity,   liminf D_b(X)/w(X)=-infinity.

For the closed window, the extra endpoint atom is at most 1/X=o(w(X)), so both statements persist. In [the original log-dense field record, M29208.w812585](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M29208.lean#L22-L25) take X=x^A and b=e. This rules out choosing c=1 at exactly B=eA over Q, although a smaller c is valid there and c=1 works at any fixed B>eA.

## Conditional bias flips

Under ordinary RH the classical prime-counting bound pi(Y)-Li(Y)=O(sqrt(Y) log Y) gives E(Y)=O(log Y/sqrt Y) by summation by parts (one boundary term and the convergent tail integral of the prime-counting error over t^2). Hence for each fixed b>1, E(X^b)/w(X) tends to zero. The limiting law of the normalized window error is the **reflection** of the normalized Mertens reciprocal error. Under RH and linear independence of the positive zeta-zero ordinates, [Lamzouri](https://arxiv.org/abs/1410.3777) identifies the continuous limiting law for the normalized logarithmic prime-product error, which agrees with the reciprocal error at this scale by [Lay, §5–6](https://arxiv.org/abs/1505.03589). Thus the set where D_b>0 has logarithmic density equal to the *negative* Mertens-race density (about 0.00000027, using the rounded complement of Lamzouri's quoted figure). A closed endpoint or a fixed X=x^A changes neither density nor the sign oscillation. The unconditional claim above does not use this bias law.

## The number-field gate

The identity works for a fixed Galois field with coefficient 1/n in E and critical dilation b=e^n as soon as a field-appropriate bound on E is available. It transfers an unbounded signed normalized error if proved for that field; the continued germ around s=1 is not such a theorem. To compare a prime-ideal product with the completely split rational prime sum, the discarded degree-f terms with f>=2, plus the quadratic logarithm correction, have finite total mass. Their tails at norm threshold X have size O_L(1/(sqrt(X) log X)): for each f>=2 sum p^(-f) over p>X^(1/f) by Chebyshev and partial summation, and the fixed ramified correction is eventually constant. For the logarithm correction use the same bound with f=2, or the smaller O_L(1/(X log X)) bound over degree-one primes. These tails are bounded at the oscillation scale and could not mask an unbounded two-sided prime-ideal oscillation if established. This is a criterion, not a claim of the necessary oscillation for every Dedekind zeta function. No Lean rerun or change to the unpublished shtuka definition.
