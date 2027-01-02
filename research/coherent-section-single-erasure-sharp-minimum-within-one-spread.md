# Exactly one extra spread test buys one arbitrary erasure

In the [rainbow support model](https://github.com/eliottcassidy2000/math/blob/e4c7310381fc17a5f2dd912d816f9bc6678b5f64/research/coherent-section-rainbow-disjoint-test-minimum-all-ranks.md), the sharp minimum to force a common scalar after losing **any one whole subgroup test** is
\[
                  1+\lceil(dm-1)/(d-1)\rceil .
\]
This works in one transformed spread for all primes $p$ and $m,d\ge2$. Necessity follows by deleting any one test and using dimension. Here is a single additional test that suffices.

Keep the same field notation, basis and coloring. There are $k=\lceil(m-1)/(d-1)\rceil$ blocks of nonhub indices, filling colors $1,\ldots,d-1$ in order in each block, with only the last block possibly incomplete. The hub at index zero alone has color zero. For $i>0$ write $a_i$ for its color. The starting tests are the $m$ axes and the $k$ images of lines with unit entries on the hub and one block and zeros elsewhere. The change of coordinates is
\[
              T(x)=e_0x_0+\sum_{i>0} e_i x_i^{p^{a_i}} .
\]

Choose distinct $c_1,\dots,c_{d-1}\in K^\times$ avoiding $1$ and, if defined, $1/k$ in the prime field. This is possible since $p^d-3\ge d-1$ (including $p=d=2$). Use the image of the one extra line through $v_0=1$, $v_i=c_{a_i}$ for $i>0$. This line differs from all previous ones. We impose no independence claim on the outputs of tests.

If the extra line is erased, the original proof applies. If a block line is erased, subtract the hub multiplier globally. Only the deleted block's axis multipliers might be nonzero. On the extra line, the coefficient of $z$ forces its multiplier to be zero, then the separate powers of $z$ in the deleted block force all the remaining multipliers to vanish.

**Missing leaf axis $i$.** Again subtract the hub multiplier globally. All axes outside the affected block $B$ now have zero output. Write $u$ for the test multiplier on $B$ with the hub, $w$ for the extra line and $\lambda_j$ for the remaining axis multipliers in $B$. For every $z\in K$, the block test gives
\[
 F(e_i z^{p^{a_i}})=u e_0 z+u e_i z^{p^{a_i}}
      +\sum_{j\in B\setminus\{i\}}(u-\lambda_j)e_j z^{p^{a_j}} .
\]
Use this at $c_{a_i}z$ in the extra test. Comparing the coefficients of $z$ and $z^{p^{a_i}}$ gives
\[
           w=u c_{a_i},\qquad
           u e_i=w\sum_{j:a_j=a_i}e_j .
\]
If $u\ne0$ this contradicts independence of the $K$-basis (the coefficient at $i$ would give $c_{a_i}=1$). Thus $u=w=0$. Every other color in $B$ gives
$\lambda_j e_j(c_{a_j}^{p^{a_j}}-c_{a_i}^{p^{a_j}})=0$.
Distinctness forces $\lambda_j=0$, and the displayed block identity kills the remaining unknown axis.

**Missing hub axis.** The block equations express $F(e_0z)$ as a linear combination of the $d$ powers $z^{p^a}$ with coefficients in $E$. These powers are linearly independent as functions on $K$ by the degree bound. The linear term forces a common multiplier $u$ on all block tests. Subtract $u$ globally. Write $b_a$ for the coefficient of $z^{p^a}$ in the remaining hub function; the linear coefficient is zero. For each occupied color in a block, the corresponding axis multiplier satisfies $\lambda_i e_i=-b_{a_i}$. If any block misses color $a$ then $b_a=0$. The extra test has zero multiplier by its linear term. For a color present in all $k$ blocks it gives
\[
                       b_a(1-kc_a^{p^a})=0.
\]
The second factor is nonzero since Frobenius fixes the prime field and $k c_a\ne1$. Hence the hub function and all remaining multipliers vanish. This proves the assertion without assuming that a basis of tested axes survived.

The erasure is of one reported subgroup, not a guarantee of correction for a falsely certified subgroup.
