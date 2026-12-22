# Sparse Prouhet smoothing extends the linear radical clock through depth seven

December 22, 2026. Extension of the direct depth 2–4 nilpotence clock [f0e5386](https://github.com/eliottcassidy2000/math/commit/f0e5386533ddc4c8dad86c4c009314dc8443e4a2), inspired by Weil's eight-mark fourth-order radix stripping [5467df7](https://github.com/eliottcassidy2000/math/commit/5467df757f9806e6dea34f9c9f7470769a31eeab). This is a uniform analytic exclusion for rational tails, not a construction of pi-specific approximants.

**Theorem.** Use D=ord_rad(q)(10), T=10^D, r=min{j>=1:q divides (T-1)^j} for gcd(q,10)=1, and take a reduced numerator u. For r=5,6,7, respectively, u/q has a digit outside {6,7} by
L=20D+1, 41D+1, 65D+1.
The distance to the infinite clean Cantor set is at least (2/9)10^(-L). Thus each of the six nilpotence depths 2,...,7 is covered by a linear-in-D bound, independent of the magnitude of the radical grid.

## Lemma: sparse smoothing before polynomial lifting

For a positive lag list h_1,...,h_r define
P(Z)=product_j(1-Z^h_j), Q(Z)=P(Z)/(1-Z)^r=product_j(1+...+Z^(h_j-1)).
Let m be the positive coefficient mass of P (also the negative mass), G=deg Q, K=Q(1)=product h_j. Let H be a positive integer.

Assume:
1. m<=8;
2. at every prime p dividing q, v_p(K)<=1;
3. 2^(s-1) K*0.12 / H^s < 1/11 for s=r-2,r-1;
4. r>=3.

Then the claimed exclusion holds with L=[H(r-1)+G+1]D+1.

Suppose the first L digits of y=u/q are clean. Write y_j={10^j y}. For each phase j=0,...,D-1, let f_j(i)=y_(j+iD), 0<=i<=H(r-1)+G. All these values lie in [0.66,0.78] because they have two known clean digits. Since P(T) is divisible by (T-1)^r, P(S) f_j(i) is integral for every input index whose stencil fits, where S is the forward shift. Its absolute value is at most 0.12 m<1, so it equals zero in the reals. This step uses the *small signed mass* rather than the large nominal binomial coefficients.

Now smooth by the positive polynomial: g_j(i)=Q(S)f_j(i), defined on 0<=i<=H(r-1). Its range is contained in an interval of length at most 0.12 K. Since (1-S)^r g_j=0 wherever the stencil fits, the g_j array agrees with a polynomial of degree at most r-1. Modulo one,
g_j(i)=Q(T)T^i 10^j u/q.

Let r' be the least nonnegative integer v such that q divides (T-1)^v Q(T); this is at most r. It is actually >=r-1: choose a witness prime p^a exactly dividing q with a>(r-1)w, w=v_p(T-1)>=1. By odd-prime LTE, v_p(Q(T))=sum_j v_p(h_j)=v_p(K)<=1<=w. Thus a-v_p(Q(T))>(r-2)w. In particular r' is either r-1 or r. No restriction on which odd primes divide q beyond the assumed lag product condition.

For s=r-1 the polynomial difference on the equally spaced subgrid 0,H,...,Hs is H^s times its unit-step difference z_j=Delta^s g_j(0). The absolute value on the spaced subgrid is <=2^(s-1)*0.12 K from its interval length, so |z_j|<1/11. If r'=r-1 this top difference is integral modulo one; small size forces it to be literally zero, reducing the polynomial degree by one. Then repeat the same spaced-subgrid argument with s=r-2. In either case at s=r'-1 one has a nonzero residue z_j mod 1 by minimality of r' and |z_j|<1/11 for each phase j.

These named residues satisfy z_(j+1)=10 z_j mod 1 and z_D=z_0 mod 1. Use the representative z_D=z_0. Every integer 10z_j-z_(j+1) has absolute value <1, hence vanishes exactly. The closed clock then gives (T-1)z_0=0 in the reals, contradiction. The distance claim follows from each clean point lying at least (2/9)10^(-L) inside its L-digit cylinder.

## Three explicit certificates

| r | lag list | positive mass m | G | K | H | top-difference bounds s=r-2,r-1 | L |
|---|---|---:|---:|---:|---:|---|---|
|5|1,1,1,2,3|7|3|6|4|.045, .0225|20D+1|
|6|1,1,2,3,4,5|6|10|120|6|4/45, 4/135|41D+1|
|7|1,1,2,3,4,5,7|8|16|840|8|.04921875, .0123046875|65D+1|

Every K has exponent <=1 at primes p coprime to 10 (only 3,7 occur), so there is no missing prime case. The sparse polynomials, ascending coefficients, are:
- r=5: [1,-3,2,1,0,-1,-2,3,-1].
- r=6: [1,-2,0,1,0,1,0,0,-2,0,0,1,0,1,0,-2,1].
- r=7: [1,-2,0,1,0,1,0,-1,0,0,-1,1,-1,1,0,0,1,0,-1,0,-1,0,2,-1].
These are verified by successive convolution with the lag binomials. All bounds strict; in particular 4/45<1/11. The order-seven mass8 certificate is exactly at the integer-lifting threshold 8*0.12=.96.

The positive smoothing Q may have large coefficient mass. It does not cost a carry, because it is applied only after the small P recurrence has been lifted. The extra H samples bound its final difference, while LTE guarantees that at most one moment layer can disappear in the smoothing. This separates the two budgets; simply applying (1-Z)^r directly cannot do so when r>=5.

## Archive connections

- [Fixed-drift Prouhet dilation](https://github.com/eliottcassidy2000/math/commit/d959a65b15945f143ae4654ece5147772e53d01a): physical scale can repair a modular wheel at a price; here the spaced samples pay the smoothing price instead of changing the radical stride.
- [Mixed-moment integral three-shadow decoder](https://github.com/eliottcassidy2000/math/commit/14ac1021ef8743bc4a635f4a8d3ac669d2079fe3): keep the named quotient polynomial rather than just its nominal vanishing order.
- [Conductor-19 joint cyclotomic filter](https://github.com/eliottcassidy2000/math/commit/8430e819318ce82b65c27708481f3f4102fe5b94): the sum of local prime valuations of all factors must be retained; here v_p(K) is the exact possible height loss.

Next: a sparse signed annihilator of degree-order eight with positive mass at most eight would need an ideal degree-seven moment identity or a different nonzero-carry certificate. No claim of its existence, no implication for arbitrary r, and no proof of pi digit recurrence.