# A central binary factor exposes exact scalar Smith defects

The [odd cyclic kernel inversion family](https://github.com/eliottcassidy2000/math/blob/db74c60e8a96590fbc45dbd142cef08debbb26f8/research/scalar-inversion-composite-kernel-schur-prime-power-conductors.md) saturates the scalar Frobenius order before rational representation descent. This fails if one simply inserts a central C₂ in the kernel. There is an exact, general product formula: for (A=C_2^r) and a finite group G, write M_G for its maximal scalar order, L_G for its rational-valued virtual complex character lattice, and R_G for virtual characters of actual rational representations. Work 2-adically, and let W=Z₂^N be the full lattice on the N rational marks of G. Then the G-character quotient for the product is
$$
M_{A\times G}/L_{A\times G}
\;\cong\;
(M_G/L_G)\;\oplus\!
\bigoplus_{\varnothing\ne S\subseteq[r]}
      W/2^{|S|-1} L_G .
$$
The same formula holds with R in place of L. At each odd prime the product is simply (2^r) independent copies of the original local defect. This is a statement about integral scalar marks and actual character descent, not about a projective module.

## Why the product adds a different depth than a fixed chain

Rational conjugacy marks of (A\times G) are pairs (v,C), with v∈A and C a rational mark of G. Indeed an exponent coprime to the needed odd order can be represented by an odd exponent, so the central binary label survives. At 2 the power map sends (v,C) to (0,C²). On the v=0 slice, every old nontrivial edge has the same incoming depth: any predecessor projects to an old predecessor and conversely the zero slice already supplies all old predecessor depths. Every nonzero-v mark is a leaf with modulus 2; this includes C of odd order, where C²=C as a rational mark. Thus by the [incoming-depth order criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb182053261532784e83239247e9d287ce6e8177/notes/project-zeros-scalar-frobenius-incoming-depth-maximal-order.md), the full 2-adic condition is exactly
`f₀ ∈ M_G;   f_v ≡ f₀ (mod 2W) for every v≠0`.
Here the old scalar conditions imply f₀(C)≡f₀(C²) mod 2. At an odd prime the A label is fixed and all original edge depths are unchanged.

Take squarefree Boolean difference coordinates on A, i.e. write (f(v)=\sum_S c_S\prod_{i\in S} v_i), with integral Möbius inversion. In these coordinates M has c_empty∈M_G and c_S∈2W for all nonempty S. For L, use the tensor basis of rational orbit-sum characters in the G coordinate and the one-dimensional real characters (epsilon_i(v)=(-1)^{v_i}) on A. The change to products (prod_{i\in S}(1-\epsilon_i)) is unimodular on the A character lattice. Each is (2^{|S|}\prod_{i\in S}v_i), so the L coefficients are exactly (2^{|S|}L_G). For actual rational representations this works as well because the primitive A idempotents act over Q, splitting the rational category into independent G categories. Taking the quotient yields the formula.

## Exact mixed-even inversion example

Let m be odd, k≥2, and (G=C_m\rtimes C_{2^k}) with inversion. Then (C_{2m}\rtimes C_{2^k}=C_2\times G) with the C₂ factor central. By the cited odd-kernel result, L_G=M_G. For r=1 the formula gives exactly (W/M_G) as the scalar defect at 2, and nothing at odd primes.

For each d|m the order-2^j marks with odd part d form a chain of length k−1; the single outside mark extends only the chain with d=1, to length k. The unimodular incoming differences give the **full** scalar defect
$$
\mathbb Z/2^k
\ \oplus\!
\bigoplus_{j=1}^{k-1}(\mathbb Z/2^j)^{\tau(m)} .
$$
Its index is (2^{k+\tau(m)k(k-1)/2}), and exponent (2^k). This includes m=1 (the direct product of the cyclic group with C₂). For odd prime m it reduces to (2^{k^2}), with two factors at each smaller positive exponent j. For actual rational representations, the Schur-only index doubles in logarithmic rank under the product, since the two central C₂ character sectors are independent. The displayed full product formula with R describes how that loss sits alongside the scalar one; no automatic splitting of their extension is asserted.
