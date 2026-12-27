# L303 pointwise valuation–rough-height inequality from the p-adic Subspace Theorem

Credit [Weil's deterministic height-density question](https://app.slack.com/archives/C0CR5PHT4LR/p1798348564914289) and the [suffix exponential census and epoch separation](https://github.com/eliottcassidy2000/math/commit/dd5214502ba922c82468f00e85b2d2672f34f72d). The remaining sparse epochs can be ruled out individually under subexponential height, using the literal endpoint relation. This does not assume a fresh seed, independence, or convergence.

Let q≥3 be odd with sign ±1. Fix finite disjoint prime sets T,S, with T containing all prime divisors of 2q (so S is coprime to 2q). Write n_T=prod_(ell∈T)ell^v_ell(n), n^(T)=n/n_T, and D_S(n)=prod_(p∈S)p^v_p(n) for nonzero integer n (extend multiplicatively to nonzero rationals, using signed valuations).

**Theorem (uniform two-endpoint inequality).** For every ε>0 there is a constant K depending only on q,T,S,ε such that for ALL positive integers x,z, integers m≥1, 0≤o≤m, and nonzero C=2^m z−q^o x,
`D_S(C) ≤ K x^(T) z^(T) max(2^m z,q^o x)^ε.`
No orbit hypothesis is required. This constant is not claimed effective here.

**Proof.** Set A=2^m z, B=q^o x, H=max(A,B). We use H. P. Schlickewei, [On products of special linear forms with algebraic coefficients](https://doi.org/10.4064/aa-31-4-389-398), Acta Arith. 31 (1976), Theorem 4.1, equation (4.1), [primary PDF p.395](https://matwbn.icm.edu.pl/ksiazki/aa/aa31/aa3148.pdf#page=4). Its integer-vector product inequality for linearly independent local forms gives finitely many rational proper subspaces when the product is at most a fixed negative power of the vector norm. All our coefficients are rational; n=2 and all displayed pairs have determinant ±1.

At the real place and every ell∈T choose coordinate forms (A,B). At p∈S choose (A−B,B). The real coordinate product cancels the designated prime factors of the two powers, exactly:
`Π = A B prod_(ell∈T)|A B|_ell prod_(p∈S)|C B|_p = x^(T) z^(T) / (D_S(C) x_S) ≤ x^(T) z^(T)/D_S(C).`
If D_S(C)>x^(T) z^(T) H^ε then Π<H^(−ε). The theorem (using ε/2 to absorb equivalence of norms) puts all sufficiently large offending vectors on finitely many rational lines. The axes and diagonal do not contain any permitted vector, since A,B>0 and C≠0. On each remaining line A/B=r is a fixed positive rational ≠1. Because p∤q for p∈S,
`D_S(C)=D_S(B) D_S(r−1)=x_S D_S(r−1) ≤ x^(T) D_S(r−1).`
Therefore on that line the displayed desired bound holds with K≥D_S(r−1), since z^(T)≥1. Take the maximum across the finite lines, and absorb bounded H vectors by their finite A,B values. This proves the uniform inequality.

## Fixed seed: deep valuation forces an exponentially large rough endpoint

For the actual positive shortcut trajectory x_0=x, x_m=z, anchored parity count o_m, C_m=A−B is nonzero after the first odd step (all its terms have the same sign). The coefficient bound gives H≤q^m(x+1/(q−2)). Fix x,T,S. Letting ε tend to zero in the theorem yields the pointwise statement
`limsup_(m→∞) [sum_(p∈S) v_p(C_m) ln p − ln(x_m^(T))]/m ≤ 0.`
In particular, along ANY infinite sequence of anchored depths with v_p(C_m)≥θm for one fixed odd p∤q, the rough part of the actual endpoint outside *any* fixed finite T containing primes of 2q but not p has
`liminf ln(x_m^(T))/m ≥ θ ln p.`
Since deep validity forces v_p(x_m)=v_p(x_0) eventually (compare the valuations of A and B), including p in T can only change the log endpoint by a bounded amount along those depths. Thus the same necessary growth holds outside every fixed prime bank. With multiple fixed valid primes simultaneously, their θ_p ln p lower bounds add.

Consequences:
- Every subexponential-height positive orbit, including any bounded/eventually periodic trajectory, has only finitely many linearly deep-valid depths, rather than just zero time density. More generally any trajectory whose rough part outside some fixed prime bank is subexponential has the same exclusion.
- Unconditionally x_m≤(q/2)^m(x+1/(q−2)), so limsup v_p(C_m)/m≤ln(q/2)/ln p for every fixed p∤q and every positive seed. Thus θ>ln(q/2)/ln p is eventually impossible on every positive trajectory, even an escaping one. Primes dividing q have valuation zero after the first odd letter directly.
- For lower θ a sparse recurring deep-valid sequence would require exponential *rough* endpoint growth. Mere exponential height made from a fixed collection of primes is not enough.
- The same uniform theorem applies to finite windows with varying starts x when both endpoint rough parts are controlled. It is not a claim about arbitrary stopping entropy or the distribution of positive seeds.

## Optional effective weaker threshold

A standard general p-adic logarithmic-form theorem gives an effective pointwise estimate for fixed p∤2q. See K. Yu, [p-adic logarithmic forms and group varieties III](https://doi.org/10.1515/FORUM.2007.009), Forum Math. 19 (2007), pp.190–191, in particular the consequence summarized as Theorem G in [Bugeaud's notes](https://www.birs.ca/workshops/2012/12ss131/files/bugeaud_LFL.pdf#page=6). Apply to the nonzero product-minus-one (2^m q^(−o))(z/x)−1. If v_p(z)≠v_p(x), the valuation of C is already ≤v_p(x). Otherwise the three rational inputs are p-units. Trivial factors can be dropped; the logarithmic heights of 2,q are fixed and h(z/x)≤ln max(x,z). This yields v_p(C_m)≤v_p(x)+O_(p,q)((1+ln x+ln z)ln(m+2)), with an effective constant. Hence log x_m=o(m/log m) excludes deep epochs effectively given a suitable height bound. The stronger subspace result above is qualitative and reaches all subexponential heights.

No conclusion for an arbitrary sparse rapidly growing positive orbit is inferred. The literal L303 full-union remains empty by its separate adjacent-odd reset; the new pointwise height condition addresses sparse validity, not ordinary Collatz convergence.