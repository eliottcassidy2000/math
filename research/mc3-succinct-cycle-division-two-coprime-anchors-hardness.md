# MC3 cycle division: one binary-encoded cycle is easy, two already give NP-completeness

This uses **MC3 in the sense of the [MC3 research group](https://richardadrien.github.io/mc3/)** and its [functional-digraph cycle semiring paper by Bridoux, Crespelle, Phan and Richard](https://arxiv.org/abs/2504.11943), following [Littlewood’s marked first-return dictionary](https://github.com/eliottcassidy2000/math/blob/387f26ec5ef21df29e610d03580a71db71b8a032/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md). This is distinct from Max-3-Cut and from rank-three Max-Cut. Our instance lists cycle lengths and multiplicities **in binary**. The paper uses \(|A|+|B|\), the number of vertices, as instance size. The result below does **not** resolve the paper's explicit-vertex division problem or contradict its fixed-A theorem.

Write \(C_a\) for an a-cycle, with \(C_a C_s=\gcd(a,s)C_{\operatorname{lcm}(a,s)}\). This is the same gcd that counts a marked determinant-one diamond's annihilator before folding the product wedge.

## One cycle: the required gcd support is computable without factoring

Given \(C_a X=B\), a target bucket \(L\) is impossible unless \(a\mid L\). Write \(L=ah\). Every contributing \(s\) can be written \(s=h d\), with \(d\mid a\) and \(\gcd(a/d,h)=1\). Its contribution to the bucket is d. The allowed d are exactly the divisors of a divisible by the full prime-power part of a supported on the primes of h:
\[
 g_a(h)=\prod_{p\mid h}p^{v_p(a)}.
\]
One can compute this as \(\gcd(a,h^{\lceil\log_2(a+1)\rceil})\) using modular powering (or by repeatedly replacing \(\gcd(a,h)\) with \(\gcd(a,g^2)\) until stationary). The smallest allowed d is itself available, so the iff condition on each bucket is just that its multiplicity is divisible by \(g_a(h)\). Choose \(s=h g_a(h)\) with the quotient multiplicity to construct X. This is deterministic polynomial time with binary data and no factoring.

## Two cycles, even one fixed to length 2: a parsimonious hardness boundary

Use binary Subset Sum on positive integers \(a_i\) and target T. For distinct odd weights without losing counts, choose an even base \(\beta>2\sum_i a_i+2n\) and replace item i by the two weights
\[
 w_{i,0}=\beta^i+1,\qquad w_{i,1}=\beta^i+2a_i+1 \quad (1\le i\le n).
\]
Use target \(T'=\sum_i\beta^i+2T+n\). There is no low-digit carry; the higher digits require exactly one weight per item. Thus this transformed Subset Sum has distinct odd weights and exactly the original solutions. The decision reduction can also directly use any odd-weight multiset.

Let the transformed weights be \(w\) with multiplicities \(m_w\), write \(W=\sum_w m_w w\), and choose an odd common multiple \(a>2W\), for instance \((2W+1)\prod w\). Trivial impossible targets can be handled separately. Form
\[
 A=C_a+C_2,\quad
 B=2(W-T')\,C_a+T'\,C_{2a}+\sum_w2m_w\,C_{2w}.
\]
All sizes and numbers of buckets have polynomial binary length. The two divisor cycles are coprime.

If \(C_s\) is a component of a quotient, its product with \(C_2\) must land at an even length in B. Length \(2a\) would force \(s=a\) or \(2a\); those choices would contribute **a** copies to the corresponding a- or 2a-bucket from \(C_a\), exceeding its budget. Thus only \(s=w,2w\) occur. Since \(a>2W\), the 2w-buckets cannot arise from \(C_a\), and their equations are precisely
\[
 x_w+2x_{2w}=2m_w .
\]
The a- and 2a-buckets then reduce to the one weighted choice
\[
 \sum_w w\,x_{2w}=T',\qquad 0\le x_{2w}\le m_w .
\]
This is a bijection with the requested subsets when the weights are distinct: selected w gives one \(C_{2w}\); unselected w gives two \(C_w\). Conversely those choices give every solution. Membership in NP on the restricted family already follows from the fixed C2: each target bucket L yields at most two candidate lengths, L and (when integral) L/2, and multiplicities fit in binary up to the total vertex count. Check the sparse products explicitly. Hence this **succinct** restricted decision is NP-complete, and the reduction preserves solution counts. It does not make a claim about unary cycle encodings.

## The same two-cycle obstruction is a gluing problem, not a failure of local division

Let \(\Pi_a\) be the first return (power) map on cycle sums:
\[
 \Pi_a(C_s)=\gcd(a,s)C_{s/\gcd(a,s)} .
\]
It is a semiring homomorphism, since iterating a product map just iterates both factors. Equivalently it is the marked first return on the \(C_a\) section. For any named length a of A, \(\Pi_a(A)\) has a fixed-point component. Consequently \(\Pi_a(X)\), if it exists, is uniquely recoverable by sparse fixed-point counts: an A containing \(C_1\) forces quotient lengths to lie among those of B, and on those lengths \(n\),
\[
 F_X(n)=F_B(n)/F_A(n),\qquad
 n x_n=F_X(n)-\sum_{s\mid n,\ s<n}s x_s,\qquad
 F_X(n)=\sum_{s\mid n}s x_s .
\]
Sort the supported lengths, compute these quotients and triangular differences by integer divisibility, and verify the resulting sparse product. This uses polynomial time without enumerating divisors of binary lengths.

In the reduction both local solutions are always present:
\[
 Y_a=2(W-T')C_1+T'C_2,\qquad Y_2=\sum_w2m_w C_w.
\]
They satisfy \(\Pi_a(A)Y_a=\Pi_a(B)\), \(\Pi_2(A)Y_2=\Pi_2(B)\), lift separately through their respective power maps, and even agree after projection to the common return:
\[
 \Pi_2(Y_a)=2W C_1=\Pi_a(Y_2).
\]
Yet a single X lifting both is equivalent to the subset-sum choice above. Thus local computability plus agreement on the overlap does **not** certify one common quotient. This is a sharp finite comparison model for keeping a marked lift across local charts, not an implication that absolute shtuka is NP-hard.

For contrast, if a cycle length a occurring in A divides all its cycle lengths, the succinct problem **is** in P: reject B lengths not divisible by a, solve the fixed-point-anchored problem after \(\Pi_a\), then lift by the one-cycle criterion. All possible products \(AX\) have lengths divisible by a, and \(\Pi_a\) is injective on combinations supported at those lengths (it divides lengths by a and multiplies multiplicities by a). In the hard family the two anchors are incomparable, and it is exactly their joint lift that costs.

[Replay](../experiments/mc3-succinct-two-cycle-division.js): 2,400 single-bucket gcd cases and 2,368 subset/quotient checks, including equality of the two local projections.

## Why the explicit-vertex boundary is different: an exact knapsack chart for a prime second cycle

For the whole family \(A=C_a+C_\ell\), with \(\ell\) prime and coprime to a, the same projections give a pseudopolynomial algorithm, hence a polynomial algorithm in the **explicit-vertex** input size of the MC3 paper. It counts quotients as well as decides existence. First compute the unique candidate projections \(Y_a,Y_\ell\) using the fixed-point ghost method, and reject if either projected division fails or if their shifted sum is not B. Here shifting the lengths of \(Y_a\) by a (multiplying each length by a) gives \(C_a X\); likewise for \(\ell\).

For an \(\ell\)-divisible bucket u of \(Y_\ell\), the only preimage cycle length is \(\ell u\), with multiplicity \(c_u/\ell\); the corresponding \(\Pi_a\) contributions are forced and have \(\ell\)-valuation at least two in their lengths. Subtract and check them. For each \(\ell\)-unit bucket u, the input lengths are \(u,\ell u\) with
\(x_u+\ell x_{\ell u}=c_u\). Put \(d_u=\gcd(a,u)\) and \(h=u/d_u\). The two choices contribute at lengths \(h,\ell h\) to \(Y_a\), both at rate \(d_u\). They partition into independent h channels:
\[
 \sum_{u:\,u/d_u=h}d_u z_u=Y_a(\ell h),\quad
 0\le z_u=x_{\ell u}\le\lfloor c_u/\ell\rfloor,\qquad
 Y_a(h)+\ell Y_a(\ell h)=\sum_{u:\,u/d_u=h} d_uc_u .
\]
Reject any other nonzero target buckets. These are exactly bounded-knapsack equations; the coefficient of \(T^{Y_a(\ell h)}\) in
\(\prod_u(1+T^{d_u}+\cdots+T^{d_u\lfloor c_u/\ell\rfloor})\)
counts the h-channel lifts. Multiply the channel counts. Standard truncated dynamic programming costs polynomial in the expanded vertex count (and in the bit lengths of the coefficients, bounded by the number of partitions of \(|B|\)); it need not be polynomial in the binary list length. Thus for the hard succinct family \(\ell=2\) this gives the appropriate explicit-size upper bound rather than purporting to settle general MC3 division.

**A genuine binary-easy side of the two-cycle family.** If all weights \(d_u\) in each h-channel form a divisibility chain, that channel's decision is polynomial even for binary multiplicities: process weights largest first, taking as many as the remaining target and the bucket cap permit. To justify the greedy step, if some solution uses fewer copies of a weight q than this choice, its residual smaller items have total at least q. Because their weights divide each other and all divide q, repeated carrying merges groups of \(d_{i+1}/d_i\) lower-weight tokens into the next denomination. If no aggregate q token can be formed, the remaining total is at most q−1 (the standard mixed-radix digit sum), a contradiction. Replace such a group by one q token and continue. This gives a test and a witness with binary arithmetic and no expansion of token multiplicities. In particular \(A=C_a+C_\ell\) is binary polynomial-time **for decision** whenever \(a\) is a prime power coprime to \(\ell\); all the \(d_u\) then lie on one chain. The hardness reduction uses incomparable weights from a general conductor, not merely the presence of two cycles.
