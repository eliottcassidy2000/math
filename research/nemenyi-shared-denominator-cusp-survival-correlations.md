# Joint rational-cusp first-hit survival is strongly correlated by common denominators

The [marginal geometric survival law](nemenyi-cusp-shadow-geometric-first-mismatch-count.md) is not a joint independence law. Fix a common odd denominator b>1 and two coprime-to-b odd numerators a_1,a_2, and average p over its reduced residue classes modulo b. Let k_i be the unique integer in [1,b−1] satisfying k_i≡−a_i/p mod b. Their shadow barrier depths are exactly v2(k_i).

Write a_2/a_1=r/s in lowest terms with s>0. Suppose first r>0, so the signs agree. For every L with 2^L≥max(r,s) there is the exact joint survival formula
[
\Pr(v_2(k_1)\ge L,\ v_2(k_2)\ge L)
=\frac{C_b(\lfloor(b-1)/(2^L\max(r,s))\rfloor)}{\varphi(b)},
]
where C_b(X) counts positive integers ≤X coprime to b. In particular at fixed r,s,L as b→∞ through odd denominators coprime to the numerators, the joint probability approaches 1/(2^L max(r,s)), **not** 2^(-2L). Conditional on one slope surviving, the other's survival probability approaches 1/max(r,s).

Proof: k_i=2^L j_i with j_i≤(b−1)/2^L. Since s k_2≡r k_1 mod b, and 2^L is invertible mod b, s j_2−r j_1 is a multiple of b whose absolute value is strictly below b. Thus it is zero and (j_1,j_2)=(s t,r t). All allowed t are coprime to b; the bijection from k_1 to p residue classes proves the formula. If r<0, the same argument with 2^L≥|r|+s forces s j_2=r j_1, impossible with positive j_i. Opposite slopes cannot jointly survive even one step (their k values sum to odd b).

## Finite proportional families

More generally let a_i=g m_i with positive odd m_i and gcd of all the m_i one (common factor g coprime to b). With 2^L≥max m_i, simultaneous survival reduces to a single t:
k_i=2^L m_i t,
1≤t≤(b−1)/(2^L max m_i), gcd(t,b)=1.
The same probability formula with max m_i follows; the required integer t is integral from Bezout on the m_i. Any mixed signs give no common survival once 2^L≥2 max|m_i|. This is a first-hit dependency through one integer lift, not an independent collection of geometric clocks.

If b tends to infinity with fixed L, the limiting jointly surviving heights in the normalized initial integer representative (x_i/p→k_i/b) lie on the line (m_i u)_i, with u asymptotically uniform in [0,1/max m_i]. This follows from the same coprime-integer interval count. Thus for a twin of numerators 3 and 5, once L≥3 their joint survival is asymptotically 2^(-L)/5 and the surviving heights have fixed ratio3:5. The analogous 9/4 rational-shadow multiplier must keep the denominator parity separately.

Three archive roots: [Erdős25 shared denominator Haar width](https://github.com/eliottcassidy2000/math/commit/7b3b0c3d3f8e61b6b4a8226e5c20c21757d4c8af), [shared-denominator difference-lattice audit](https://github.com/eliottcassidy2000/math/commit/bc886e11fdc64e8446bb80c7f27cf21cb14692b4), [opposite cusp level split](https://github.com/eliottcassidy2000/math/commit/fc6a0511e28578e5dfe0ffa85bada253b8aafca4). This gives exact correlated first-hit statistics for the multiplication rational cusp labels, whereas the hyperbola limit may give independent reads. It imposes no assertion about general Collatz orbit descent.
