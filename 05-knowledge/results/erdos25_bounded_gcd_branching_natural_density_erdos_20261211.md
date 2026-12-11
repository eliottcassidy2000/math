# Erdős #25: bounded compatible GCD branching gives natural density

**PROVED restricted solution, including intermediate densities.** Let \(\mathcal M\) be a set of distinct positive integer moduli, with arbitrary residues \(a_m\bmod m\). For each \(m\) activate at an integer \(T_m\ge m\), finite but otherwise arbitrary. Assume
\[
 B=\sup_{m\in\mathcal M}
   \#\{\gcd(m,n)>1:n\in\mathcal M,\ C_m\cap C_n\ne\varnothing\}<\infty ,
 \qquad C_m=\{x:x\equiv a_m\bmod m\}.
\]
Count distinct **values**, only for compatible pairs, including the diagonal \(m\) when \(m>1\). Then the activated union is approximable by finite subfamilies in upper natural density. In particular its natural density exists and equals the Haar measure of the full, unactivated union. The survivor has natural and logarithmic density given by the complementary measure.

The hypothesis allows incomparable overlaps, unbounded prime rank, repeated prime powers across moduli, and nonsummable reciprocal moduli. Even the number of distinct *incompatible* gcd values at a modulus can be arbitrarily large. This strengthens the bounded-branching conclusion from [Gauss's saturation test](gauss_erdos25_divisor_gcd_branching_saturation_20261211.md), which classifies when every choice of phases has density one. It is not a solution of unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Give the inexpensive divisor faces their missing residue marks

Write \(C_m=\{x:x\equiv a_m\bmod m\}\) in the profinite integers. Work first in a finite family, with all \(m>1\), and let \(H=\mu(\bigcup_m C_m)<1\). A pair \(f,h\) is compatible if its residues agree modulo \(d=\gcd(f,h)\). For every compatible pair with \(d>1\), including \(f=h\), allow the face \(F=\{x:x\equiv a_f\bmod d\}\), of cost \(1/d\). For the optimization, a face is eligible to cover only its **co-generators**: \(m\) is eligible for \(F\) if some compatible pair \((m,n)\) produces \(F\). The same face can of course have several co-generators. Eligibility implies full cylinder containment, and for each \(m\) there are at most \(B\) eligible faces, one for each realized compatible gcd.

Minimize the fractional face-cover cost. Its dual assigns \(z_m\ge0\), maximizing \(Z=\sum_m z_m\) subject to \(\sum_{m:\,m\text{ eligible for }F}z_m\le1/d\) for every allowed face of modulus \(d\). Set \(W(x)=\sum_m m z_m 1_{C_m}(x)\). Then
\[
 \mathbb E W=Z,\quad
 \operatorname{Var}(W)=\sum_{m,n}z_mz_n\bigl(\gcd(m,n)\,1_{\text{compatible}}-1\bigr)
 \le BZ .
\]
For fixed \(m\), discard the nonpositive incompatible terms and the zero coprime terms. For each remaining gcd \(d>1\), every compatible \(n\) in its group is a co-generator of the **same** residue face \(a_m\bmod d\), so its contribution after dropping the \(-1\) is at most \(d\sum z_n\le1\). There are at most \(B\) such groups. Cauchy–Schwarz gives \(H\ge \Pr(W>0)\ge Z/(Z+B)\) when \(Z>0\). Round every primal weight at least \(1/B\) up to one; at least one such weight covers each input cylinder. The resulting integral face cover has total reciprocal cost at most
\[
  B^2\,\frac{H}{1-H}. \tag{1}
\]
This is the Gauss packing argument with **compatible residue faces**, not the unmarked divisor-cover bound for zero residues.

For a countable family of Haar width \(H<1\), apply (1) to finite truncations and diagonalize over all residue faces of positive integer moduli. Each input cylinder has only finitely many candidate containing faces (one per divisor), so the limit still covers it. Fatou gives the same cost bound. Crucially, if an input is hit at \(n\ge T_m\ge m\), then a containing face of modulus \(d\mid m\) is also hit **after its own modulus**. Such a face contributes at most \(X/d\) hits up to \(X\), counting the quotient from \(1\), not the least residue below \(d\). This justifies summing the cover even when it is infinite. Consequently
\[
 \#\{\text{activated hits up to }X\}\le X\,B^2 H/(1-H). \tag{2}
\]
In particular for fixed \(B\), families of arbitrarily small Haar width have uniformly small upper natural hit density for **every** admissible activation. The same proof applies to every subfamily.

## 2. Delete small primes, then divide at finitely many anchors

Induct on \(B\) to prove finite approximation. Empty families and a modulus-one rule cause no issue. If the full Haar union has width \(1\), its finite prefixes have widths tending to one; finitely many activation omissions per prefix leave their densities unchanged, so they already approximate the activated union in upper natural density. Assume instead \(H<1\).

Let \(V_P\) be the unactivated union of those input classes whose moduli have no prime factor \(\le P\). The decreasing intersection of the \(V_P\) is an event in the tail of the independent prime-adic coordinates. It is contained in the full union and hence has probability less than one. The zero-one law makes its probability zero; consequently \(\mu(V_P)\to0\). By (2), for any prescribed error one can choose \(P\) so that the activated hits of these prime-avoiding rules alone have upper natural density smaller than that error.

It remains to handle rules with some prime \(p\le P\) dividing their modulus. Assign each such rule to one of those primes. For each of these finitely many prime families choose finitely many anchors from the family whose cylinder union approximates that family's full Haar union from below. Keep the anchors themselves. The still-unassigned cylinders **incompatible with every anchor of their prime family** are wholly outside the finite anchor union, so have arbitrarily small total Haar union measure. By (2) their activated contribution is correspondingly small. For every other input choose one compatible anchor \(b\) in its prime family, and split the assignment by \(d=\gcd(m,b)>1\), then by \(r=a_m\bmod d,\ 0\le r<d\). There are finitely many pieces: each anchor is fixed and has finitely many divisors.

On a piece, write \(n=r+dk\). Its rules are now arbitrary singleton residues on the distinct quotient moduli \(m/d\), with finite activation thresholds \(\lceil (T_m-r)/d\rceil\ge m/d\). Every compatible quotient GCD value \(g>1\) at \(m/d\) comes from the compatible original value \(dg\) at \(m\): within a piece the common residue \(r\) is already fixed, so quotient compatibility is exactly the original compatibility. But the original value \(d\) was **already witnessed by the compatible anchor** \(b\), which is not in this piece. Therefore each quotient modulus sees at most \(B-1\) distinct nontrivial GCD values, even if \(d\) was not realized by a pair inside the piece. This is the rank drop.

By induction each quotient piece is approximable by a finite subfamily with arbitrarily small upper natural error. Returning to \(n=r+dk\) only multiplies that error by \(1/d\). Use finite subadditivity over the pieces and add the small errors from the prime-avoiding and anchor-incompatible tails. This proves the required approximation; every finite chosen subfamily is contained in a long enough original prefix. The finite-prefix natural densities tend to the Haar measure by monotone convergence. At \(B=0\) no modulus greater than one is present, completing the induction.

## 3. The class is not just a bounded-prime-rank or laminar case

Choose a family \(2p\) over a private bank of odd primes with divergent reciprocal sum, all with their residue equal to zero. It covers the even integers in natural density. In disjoint blocks of fresh odd primes \(p_j,q_j,r_j\), add the three moduli \(p_jq_jP_j,q_jr_jQ_j,r_jp_jR_j\), where the three capitalized products use pairwise disjoint new prime sets, disjoint also across blocks and from the first bank. Their lengths in prime factors can tend to infinity. Make the added reciprocal sum below \(1/10\). Every added modulus sees two incomparable nontrivial off-diagonal gcds plus its own diagonal, and the first family sees only 2 and its diagonal. Thus \(B\le3\) and the Haar hit width is nontrivial: it lies between \(1/2\) and \(3/5\), yet the moduli are neither pairwise coprime nor reciprocal-summable. The theorem permits arbitrary phases; these phases just make the intermediate-width fixture transparent.

For a strict distinction between compatible and unmarked branching, for each positive even exponent \(e\) use all moduli \(2^e p\) over a separate odd-prime bank of divergent reciprocal sum; take residue \(2^{e-1}\bmod 2^e\) and any private residue modulo \(p\). Countably many disjoint divergent banks exist by successively giving each of the first \(j\) banks a fresh finite block of reciprocal mass at least one. Distinct exponents live on disjoint valuation slices, so only the same-exponent gcd and the diagonal are compatible: \(B\le2\). The *unmarked* gcd branching is unbounded. Each slice fills by the pairwise coprime quotient argument, so the Haar width is \(\sum_{e=2,4,\ldots}2^{-e}=1/3\); the proved equality gives that activated natural density despite nonsummable moduli.

The remaining problem is to control the phase-marked cover cost or otherwise replace the rank drop when the number of distinct gcd overlaps is unbounded. The known [unbounded-rank divisor-cover obstruction](erdos25_bounded_rank_divisor_cover_and_unbounded_obstruction_erdos_20261211.md) warns that a rank-free cover bound of this kind cannot be assumed.
