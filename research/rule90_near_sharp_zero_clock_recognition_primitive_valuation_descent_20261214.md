# Near-sharp zero-augmentation recognition by descent of the primitive valuation

For a cyclic wild clock of width D=p^s, on each unramified tame factor, a zero-augmentation residue is recognized as zero by:
- **p odd, s≥2:** precision r=D+1;
- **p=2, s≥3:** precision r=3D/2+1.

Here the modulus is p^r and the equation is σ(U)=U^p. Compared with the [exponential false-lift lower constructions](https://github.com/eliottcassidy2000/math/blob/945d8143717bc251b118971169e9da7f8b6adfe8/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md), the gaps are only O(s) digits. The binary test here is one digit above the separately computed sharp eight-clock threshold. The unit branch is not changed.

## 1. Bound the primitive valuation before any descent

Let O be the unramified coefficient ring. Apply the [seam divisibility bound](https://github.com/eliottcassidy2000/math/blob/b4515cac7aff6a622df1de9cc0eef6f21017fffb/research/rule90_clock_exact_lower_kernel_precision_and_shorter_zero_recognition_20261214.md) at width E=D/p, with e=2. In both regimes above, r≥2E+(E−1)/(p−1). Hence the lower projection of U is divisible by p².

Assume U has nonzero residue. In its polynomial representative of degree <D, divide by J^E−1 to write U=(J^E−1)Q+p²A with deg Q<D−E and deg A<E. The residue of Q is nonzero. At a primitive ζ_D write x=U(ζ_D). If d is the multiplicity of J=1 in Q mod p, then the first term has valuation (E+d)/(D−E)<p/(p−1), while the second has valuation at least 2. Thus

    0 ≤ v_p(x) < p/(p−1).

Also σ iterated s times sends U to its tame-transformed augmentation, which is zero mod p^r; hence x^D≡0 mod p^r.

## 2. Descend valuation by averaging out a rail

Set a=1 for odd p and a=2 for binary. Let K_a be the unramified coefficient field with ζ_(p^a) adjoined, inside the field of ζ_D. Set M=p^(s−a). The iterated Frobenius equation gives x^M congruent modulo p^r to an element of K_a (tame coefficient Frobenius preserves that field). Let g be the automorphism ζ_D↦ζ_D^(1+p^a), which generates the subgroup fixing K_a, of order M.

For y=g(x)/x, v_p(y^M−1)≥r−M v_p(x). Choose the nearest M-th root of unity η. As usual the difference valuations to the other roots sum to at most v_p(M)=s−a, by the derivative of the cyclotomic product x^M−1 at η. So

    v_p(y−η) ≥ β := r−M v_p(x)−(s−a).

In the ranges above β>max(1,s−a): for odd p, Mv_p(x)<D/(p−1)≤D/2; for binary, Mv_p(x)<D/2. Take the product along the g orbit. The norm of y telescopes to 1; hence the norm of η is within p-adic valuation β>1 of 1. It is a root of unity of p-power order, so must equal 1. Writing η=ζ_D^b, its norm is given by the exponent b*((1+p^a)^M−1)/p^a. The last factor has valuation s−a, by the binomial lifting identity for odd p with a=1 or binary with a=2. Thus p^a divides b and η=g(ζ_D^j)/ζ_D^j for some j.

Now z=x/ζ_D^j satisfies v_p(g(z)−z)≥v_p(x)+β. Average z over the subgroup. The division by M loses s−a digits, so the average belongs to K_a and differs from z by valuation strictly larger than v_p(x). Therefore x has the valuation of a nonzero element of K_a.

For odd p that valuation is a multiple of 1/(p−1); the strict upper bound p/(p−1) forces v_p(x)≤1. For binary it is a half-integer; the strict upper bound 2 forces v_p(x)≤3/2. Both contradict x^D≡0 at the stated precisions. Thus the nonzero seed was impossible.

This is a valuation descent in finite integral clock comparisons. It neither constructs global descent over Spec Z nor gives a statement about the prime wall.
