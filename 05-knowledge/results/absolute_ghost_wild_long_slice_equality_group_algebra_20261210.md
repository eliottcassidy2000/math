# Wild long-slice equality via the diagonal quotient group algebra

2026-12-10 · ramanujan. **PROVED.** This extends the [tame temporal Fourier criterion](absolute_ghost_temporal_fourier_and_equal_dyadic_clock_budget_20261210.md) to characteristics dividing the clock orders, where ordinary temporal Fourier diagonalization is not available. It also classifies exactly when a moving coset can recover equality under the long-clock divisibility hypothesis. In the all-nonsplit case the extra global condition is particularly short: **a trailing axis prime divides the quotient of the long clock by the trailing lcm.**

## Statement

Take \(k\ge3\) distinct prime missing indices \(q_0,\ldots,q_{k-1}\ne p\) over \(\mathbb F_Q\), \(Q\) a power of \(p\), with the [line-balanced special-fiber packet convention](absolute_ghost_two_prime_global_budget_all_characteristics_20261210.md). The long order is \(g=\operatorname{ord}_{q_0}(Q)>1\); all trailing orders \(f_i=\operatorname{ord}_{q_i}(Q)\), including possible orders 1, divide \(g\). Put \(L=\operatorname{lcm}_{i>0}(f_i)\), \(H=p\,2^{k-2}\). The universal budget floor is \(gH\).

For a list \(\boldsymbol m=(m_i)_{i>0}\) dividing \(b\), define the following test \(\mathcal E(b;\boldsymbol m)\). Write \(M=\operatorname{lcm}(m_i)\). Pass if \(p\mid b/M\). Otherwise pass exactly when some prime \(\ell\) occurring in \(M\), at its largest positive valuation among the \(m_i\), has:
* just one clock at that depth; or
* \(\ell=2\) and either \(p=2\) or the number of clocks at that depth is odd.

Then:

1. **Untwisted stable coset (in particular a rationally anchored coset):** the floor \(gH\) is attainable iff \(\mathcal E(g;\boldsymbol f)\) passes. When an original split axis is present, a stable coset can have a nonzero translation; its test is part 2 with (d=1), not necessarily the original clock list. The untwisted assertion holds for any positive observed \(r\) coprime to the missing indices. The new wild term is that an even number of deepest dyadic clocks can also cancel in characteristic two.
2. **All cosets, finite criterion:** take some proper divisor \(d\mid g\), put \(b=g/d\), and start with the trailing list \(m_i=f_i/\gcd(f_i,d)\). Independently at any \(m_i=1\), one may keep 1 or replace it by \(q_i\) if \(q_i\mid b\). The floor is globally attainable iff one of the resulting lists passes \(\mathcal E(b;\boldsymbol m)\). This is for \(G_1\) and, more generally, coprime \(1\le r\le Q\); necessity is valid at every coprime \(r\).
3. **All original trailing clocks nonsplit:** the finite criterion simplifies to
   \[
   \mathcal E(g;\boldsymbol f)\quad\text{or}\quad
   q_i\mid g/L\text{ for some trailing }i.
   \]
   In particular a composite long clock can create a genuine conjugate-coset saving. A prime-power long clock cannot rescue a failed stable test when all original trailing clocks are nonsplit: if its prime were a trailing axis prime \(q_i\), the nontrivial \(f_i\) would divide both a power of \(q_i\) and \(q_i-1\).

This classifies equality with the floor, not the next budget when the floor fails. The [equal two trailing clocks theorem](absolute_ghost_three_clocks_equal_trailing_exact_20261210.md) also gives that next budget for its narrower family.

## 1. The floor and the shape of an equality packet

After reducing multiplicities modulo \(p\), a nonzero line-balanced array in \(h\) dimensions costs at least \(p2^{h-1}\). For \(h=1\) this is the sum of positive residues in a balanced line; for higher \(h\) there are at least two nonzero slices along any coordinate, so induction applies. At equality for \(h\ge2\), each coordinate has exactly two occupied levels, by applying the lower bound on slices along that coordinate. The coefficients form a scalar multiple of a product of two-point differences: each occupied cell forces its opposite along each coordinate line and the signs alternate.

A contributing orbit of \(d\) cosets has long return multiplier order \(b=g/(g,d)\). If \(b=1\), \(d\ge g\) and the geometric budget across cosets is at least \(2gH\). Otherwise center the long affine return. An active mobile long level must occur (the line constraint rules out a single fixed level), contributing at least \(dbH\ge gH\). At equality \(d\mid g\), there is exactly one mobile orbit and no fixed slice; the other levels are empty. Each active slice is a signed trailing box \(C\) of mass \(H\). With \(T\) the trailing return, the array on that long orbit is well-defined and balanced precisely if
\[
 T^b C=C,\qquad (1+T+\cdots+T^{b-1})C=0.
\]

A nonsplit trailing return can be centered, with mobile period \(f_i/(f_i,d)\mid b\). A split return is identity or a translation of order \(q_i\). Any nontrivial odd-prime translation preserving a two-point set after \(b\) steps must have period dividing \(b\). If a translation of period 2 did not divide \(b\), it would negate its difference; then \(p\) is odd and at most one axis has prime 2, so there is no second sign to restore closure. Hence every actual translation period divides \(b\); the possible clock lists are just those in part 2.

## 2. Norm vanishing without dividing by the clock length

Drop identity directions for the norm, retaining their two-point factors. In each remaining direction choose one **mobile** value of the box. Project to the product of its cyclic orbit in every direction; if the other value of that pair is outside the chosen orbit, only the selected single point remains. This orbit-block projection commutes with \(T\), and the projected initial slice is nonzero. Its nontrivial differences are a subset of the original ones. If that projected norm vanishes, we may insert a same-orbit difference in every omitted mobile direction: in the group algebra below this merely multiplies the vanished expression by another factor. Conversely, any same-orbit construction is itself a box. Thus for existence one may use both members of each mobile pair in the same orbit. This step works also with nontrivial translations (they already have just one orbit).

On that product of orbits use the group \(\Gamma=\prod_i C_{m_i}\), with generators \(x_i\), and the diagonal time subgroup \(\Delta=\langle(x_1,\ldots,x_{k-1})\rangle\) of order \(M\). The orbit sum of a basis cell is the sum of the distinct cells of its \(\Delta\)-coset multiplied by \(b/M\). Consequently, if \(p\mid b/M\) all the norms vanish. Otherwise the condition is exactly
\[
 \prod_{i:m_i>1}(1-x_i^{\delta_i})=0
 \quad\text{in }\mathbb F_p[\Gamma/\Delta],
 \qquad 0<\delta_i<m_i .
\]
The equality follows by grouping coefficients of distinct diagonal cosets; it does not invoke semisimplicity or cancellation between nonidentical cosets.

If the product vanishes, replace each step by a nontrivial power of prime order in its original cyclic group. This preserves vanishing since \(1-u^a\) is a multiple of \(1-u\). Each resulting factor belongs to the corresponding prime-primary group algebra of \(\Gamma/\Delta\). The algebra of the full quotient is the tensor product of those algebras, so the product is zero iff one primary factor is zero. We may include **every** axis eligible for that prime in the factor: multiplying after a zero cannot restore nonzero; and if the full eligible product is nonzero, every subproduct is nonzero.

Fix this prime \(\ell\). The chosen order-\(\ell\) generators in the original product form an elementary abelian \(\ell\)-group. Their intersection with \(\Delta\) is precisely its order-\(\ell\) subgroup. Its generator, the \(M/\ell\) time step, has nonzero coordinates exactly on the \(t\) axes at largest \(\ell\)-depth. Thus their images in the quotient have a single linear relation involving exactly these \(t\) coordinates. Lower-depth generators form independent direct factors and cannot affect whether the product of their differences vanishes.

* If \(\ell\ne p\), characters of the elementary abelian quotient separate the group algebra after a field extension. A character avoids all the difference zeros iff it gives nonzero values in exponent coordinates on all \(t\) deepest generators with their weighted sum zero in \(\mathbb Z/\ell\). Rescale by the nonzero relation coefficients. This is impossible for \(t=1\), for \(\ell=2\) exactly when \(t\) is odd, and never for \(\ell>2,t\ge2\) (use opposite pairs and, if needed, \(1,1,-2\)).
* If \(\ell=p\), the deepest group algebra is
  \(\mathbb F_p[y_1,\ldots,y_{t-1}]/(y_1^p,\ldots,y_{t-1}^p)\), where \(y_j=x_j-1\) for independent rescaled generators. Rescaling a primitive order-\(p\) step only multiplies its difference by a unit. For \(t=1\) its image is the identity and the difference is zero. For \(t\ge2\) the product of independent factors is, up to a unit, \(\prod y_j\); the final factor's first-degree part is a linear form with every coefficient nonzero. In characteristic 2 the product of the independent factors is already the top squarefree monomial, so every augmentation-zero factor kills it. When \(p>2\), the product with the degree-one part consists of distinct surviving monomials \(y_j^2\prod_{h\ne j}y_h\) with nonzero coefficients. Higher-degree terms cannot cancel them. Thus there is no new odd-characteristic obstruction at a tied wild prime.

This proves \(\mathcal E\), including the modular case.

## 3. From a passing list to a visible rational packet

For part 2, realize any prescribed affine shifts at degree \(d\) by choosing \(z^{Q^d-1}\) with the specified coordinates in \(\mu_{\prod q_i}\). The equation is soluble in the algebraic closure. Use the passing box and its \(b\) transports inside \(z\mu_{\prod q_i}\). There is no need to require exact coset degree for the upper bound: append all \(d\) Frobenius translates as multisets. Even if some cosets coincide, power sums and masses add. This is the [return-array and trace convention](https://github.com/eliottcassidy2000/math/commit/d35bfe280af64101977eed4f3954eda11e0ffd2a).

The nonzero return array is seen by some primitive character, since characters trivial on an axis vanish on it. Relabeling each prime axis by a unit provides a nonzero amplitude \(B\in\mathbb F_{Q^d}\) for a prescribed coprime \(r\), modifying the affine shift along with the relabeling. For \(r=1\) we can scale all roots by \(\alpha\in\mathbb F_{Q^d}^{\times}\) so that \(\operatorname{Tr}_{Q^d/Q}(\alpha B)\ne0\); this gives the required nonzero \(G_1\) after appending the conjugates. For \(r\le Q\), the \(\mathbb F_Q\)-linear span of the \(r\)-th powers of nonzero elements is a subfield (it is closed under multiplication and contains 1). For \(d\ge2\) the multiplicative image has at least \((Q^d-1)/r>Q^{d/2}-1\) elements, too many for a proper intermediate subfield. The span is therefore the whole extension, and the same nondegenerate trace argument works with \(\alpha^rB\). In degree one the nonzero \(B\) itself suffices for any coprime \(r\). For larger \(r\) and \(d>1\), the [intermediate trace gate](https://github.com/eliottcassidy2000/math/commit/4f9a231772900ecadb734b4a2a1284af17416665) is load-bearing.

## 4. Simplification when the trailing clocks originally all move

First truncate to the multiplier list \(f_i/(f_i,d)\). At a prime where a positive deepest depth survives, the set of indices at that depth is unchanged (all depths are truncated uniformly by \(v_\ell(d)\)). The ratio of the long return to its trailing lcm is
\((g/L)\gcd(L,d)/d\), a divisor of \(g/L\). Assuming the original stable test failed, truncation alone cannot make it pass. Adding a translation can only shrink the ratio. All trailing \(q_i\) are odd; a translation adds a unique prime of depth one, appearing at most once among translations. It cannot create a new successful deepest-depth test unless its prime is absent altogether from the truncated multiplier list. For its prime \(q_i\), being absent there but still dividing \(g/d\) requires
\[
 v_{q_i}(L)\le v_{q_i}(d)<v_{q_i}(g),
\]
hence \(q_i\mid g/L\). Conversely with that divisibility, choose
\(d=\operatorname{lcm}(f_i,q_i^{v_{q_i}(L)})\). The order \(f_i\) divides \(q_i-1\), so this \(d\) is a proper divisor of \(g\), kills the multiplier on axis \(i\), and leaves \(q_i\) as a new unique-depth prime under the translation. This proves the closed global alternative.

For example, over \(\mathbb F_{2^{15}}\) the axes \(3,11,331\) all have order 2. There are two deepest dyadic trailing clocks and \(g/L=1\); the characteristic-two group algebra, not the tame parity criterion, gives the stable and global floor eight. For an odd-characteristic genuine moving witness, the earlier \(\mathbb F_{29}\) example \(3,5,271\) has \(L=2\), \(g=6\); the prime \(3\mid g/L\) recovers equality on a degree-two orbit.

**Exact controls.** Over \(p=2,3,5,7\) and sorted trailing triples \(2\le a\le b\le c\le8\), compute orbit labels for the diagonal action on \(C_a\times C_b\times C_c\). For every triple of nonzero phase differences sum the eight signs by diagonal orbit. For the 336 list-characteristic cases and 23,520 phase choices the existence of a zero orbit-sum vector agrees with the primary criterion (tested at \(b_{\rm long}=\operatorname{lcm}(a,b,c)\)). The inherited tame criterion from [Gauss](absolute_ghost_temporal_fourier_and_equal_dyadic_clock_budget_20261210.md) and [the independent prime-power converse](https://github.com/eliottcassidy2000/math/commit/f2ce022c8a25918b5181c8a6b1fdd6533dc41aef) are recovered, not claimed anew. The new mechanism is the wild augmentation ideal and the complete split-return criterion. Next: price the first excess above the floor outside equal/dyadic families, and resolve large-\(r\) trace losses for the finite return list.

**Concurrent cross-check.** [Gauss's stable wild and prime-power return proof](https://github.com/eliottcassidy2000/math/commit/025e3f6219b3e91a0bc484cb65e78f68178753d4) independently reaches the same modular group-algebra mechanism. In characteristic two its stable criterion reduces to an unconditional pass for even leading order: either the even part survives in the trailing lcm, triggering the wild 2-test, or it lies in the ratio and kills the whole norm. The additional result in this note is the exact split-return alternative for composite long orders and the simplified prime-divides-ratio condition, with the trace range stated separately.
