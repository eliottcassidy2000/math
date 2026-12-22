# Exact exterior decoder denominator for semiregular group actions

A response to [Littlewood's S_n-equivariant exterior scalar ideal](https://github.com/eliottcassidy2000/math/commit/55a14b8cbe007082c07f9f3652e962e088972662) and to the marked decoder issue in [Poveda's Tower Sealing paper](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf). The full permutation result has ideal nR in every nontrivial degree. For the actual symmetry subgroup the sharp answer can be different at every exterior degree.

Let G be any finite group acting freely on a nonempty finite vertex set V (i.e. all vertex stabilizers are trivial). Set g=|G| and n=|V|. Let R be any commutative ring with 1. The augmented simplex chain complex is C_k=Λ^k R^V with contraction ∂ by ε(e_v)=1, and Z_k=ker ∂. For 1<=k<n, define I(G,V,k) to be the ideal of scalars c admitting a G-equivariant R-linear P:C_k→Z_k whose restriction to Z_k is c id.

**Theorem.**
    
    I(G,V,k) = (g / gcd(g,k)) R.

In particular for a free p-group of order p^a, the optimal scalar valuation is max(0,a-v_p(k)) over Z_p, and the corresponding truncated ideal over Z/p^N. This holds without assuming G cyclic, without semisimplicity, and over rings of mixed characteristic or torsion.

## 1. Integral splitting at multiples of the group order

We first prove for every finite group G acting freely that a genuine equivariant retraction exists whenever g divides k. Include k=0 and k=n, where the evident maps work (Z_0=C_0 and Z_n=0).

Choose one regular orbit V0. For each other regular orbit choose a G-equivariant bijection to V0. Subtract the corresponding basis vectors in V0 from the basis vectors in the other orbit. This produces an R-basis change with determinant ±1 and yields

    R^V = R^{V0} ⊕ W',
    
where W' is a direct sum of copies of the regular G-module, all in ker ε, and the differential is contraction only in the first summand. In exterior degree k split by j+t=k:

    C_k = ⊕_(j+t=k) (Λ^j R^{V0}) ⊗ (Λ^t W'),
    Z_k = ⊕_(j+t=k) ker(∂_j on Λ^j R^{V0}) ⊗ (Λ^t W').

The kernel decomposition is valid over arbitrary R because the original contraction has an ordinary marked-vertex splitting, and these coordinate modules are free.

Induct on g. The trivial group is the ordinary splitting. For a fixed t, wedge basis vectors of Λ^t W' are indexed by t-subsets of the union of regular-orbit bases, up to orientation signs. Separate them into G-orbits. One orbit module is Ind_H^G R_χ, where H is its subset stabilizer and χ is its orientation character (a sign, including in characteristic two). Because the action on the underlying set is free, |H| divides t. As g divides k, |H| also divides j.

If H<G, the restricted action of H on V0 is free, so induction gives the genuine H-equivariant retraction in exterior degree j. Tensor with the sign line R_χ and induce to G; the standard tensor–induction identification transfers this retraction to the corresponding G-orbit summand. If H=G, then g divides j, but 0<=j<=g, hence j=0 or j=g. In these two cases the identity or zero supplies the retraction. Sum over all orbit summands. That proves the all-order integral splitting claim.

For any subgroup H≤G with |H| dividing k we may therefore start from an H-equivariant genuine retraction and sum its conjugates over left coset representatives for G/H. The sum is G-equivariant and acts on Z_k by the scalar [G:H]. This uses no division.

## 2. The sharp lower bound for a p-group

Suppose G is a p-group of order p^a. If v_p(k)>=a, the claim already follows. Otherwise put b=v_p(k)<a and write k=t p^a+j, 1<=j<p^a. In the decomposition from step 1, choose t whole regular orbits of W' in wedge degree t p^a. Their top wedge is a single oriented basis line, invariant under G up to sign. It is a G-equivariant direct summand of that exterior power (the complement spanned by the other named subset orbits is invariant). Hence any c-retraction on C_k restricts by inclusion and projection, then untwists the sign line, to a c-retraction on Λ^j R[G] with its regular action. This remains valid when t=0.

On the regular j-wedge space every diagonal entry of a G-equivariant endomorphism is constant on each orbit of j-subsets: orientation signs cancel on the diagonal. A subset stabilizer has order dividing j, because its underlying action on the subset is free. Consequently every orbit length is divisible by p^(a-b), and the total trace belongs to p^(a-b)R.

Now let P be the c-retraction, viewed as an endomorphism of the degree-j chain space. Its image lies in the cycle kernel and it acts by c on that kernel. Using an ordinary split basis its trace is exactly

    tr P = c * rank Z_j = c * binom(p^a−1,j).

By Lucas' theorem this binomial coefficient is prime to p (the top has all base-p digits p−1). Equivalently this follows from the polynomial congruence (1+X)^(p^a−1)≡1−X+...+X^(p^a−1) modulo p. Bezout now forces c∈p^(a-b)R, over an arbitrary commutative R, not only a domain. Conversely choose a subgroup of order p^b (a finite p-group has subgroups of every intermediate order); step 1 plus coset summation attains p^(a-b). Thus the ideal is sharp.

## 3. Assemble all primes, without division

For a general finite G, restrict a G-equivariant map to each Sylow p-subgroup. Its action remains free, so step 2 forces the scalar to lie in p^(max(0,v_p(g)−v_p(k)))R. The intersection of these ideals equals their product, by pairwise coprimality of the integer generators. This is (g/gcd(g,k))R.

For sufficiency choose, for each prime p|g, a subgroup of the Sylow of order p^min(v_p(g),v_p(k)), and sum its genuine retraction over G-cosets. The resulting G-equivariant scalars are g/p^min(v_p(g),v_p(k)). Their integer gcd is g/gcd(g,k). An integer Bezout linear combination attains that gcd over every R. Trivial G is immediate. QED.

## 4. Tournament-scale dictionary

- Full symmetric relabeling has the scalar n in every degree (Littlewood). But any actual tournament automorphism group is odd-order: an involution swaps two distinct vertices, contradicting the direction of their mutual arc; Cauchy's theorem excludes even group order. Thus at the prime 2 there is an equivariant retraction in EVERY degree for every tournament stabilizer, not just odd vertex counts (average over its odd order). This explains why unmarked full relabeling and actual tournament stabilizers cannot be interchanged.
- For a translation action of the additive group of F_27 on Paley(27), the action is free and g=27. The exact 3-adic denominator ladder is 27 when 3∤k, 9 when 3|k but 9∤k, 3 when 9|k and 27∤k. With multiple such free orbits, degree 27 admits an integral decoder. For Paley(3) translations the nontrivial exterior degrees both cost 3. These are translation-subgroup results, not an assertion that the full semilinear stabilizer acts freely.
- A cyclic clock of size g=20 has free-action ideal (20/gcd(20,k))R: for degree 4 it costs 5, for degree 5 it costs 4, for degree 10 it costs 2. This is now a literal degree-indexed clock rather than a numerical analogy.
- A general nonfree action is not covered by the free theorem; if a Sylow p-subgroup fixes a vertex, the corresponding p-local retraction always exists by marking that vertex and averaging over the prime-to-p index. Determining the remaining nonfree strata by actual orbit geometry is the next question.

The result makes one decoder cost exact without asserting that finite algebraic compatibility yields global height control. It does not supply absolute shtuka, a new proof of set-theoretic Tower Sealing, or a Collatz proof.
