# Relative cyclotomic rails save p more Frobenius digits

For a p-primary cyclic clock of width D=p^s with s>=2, an exact seed is recognizable modulo p^r with
`r = D + (D−1)/(p−1) − p.`
This improves the general cyclic precision of [Hadamard's uniformizer seam](https://github.com/eliottcassidy2000/math/blob/b4515cac7aff6a622df1de9cc0eef6f21017fffb/research/rule90_clock_exact_lower_kernel_precision_and_shorter_zero_recognition_20261214.md) by p digits. It is a sufficient bound, not asserted sharp. On the eight-clock it gives 13; [Neményi's exhaustive calculation](https://github.com/eliottcassidy2000/math/blob/4cc6f7e834eab4592f5301431e9a8ba1eb43342d/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md#exact-12-digit-stop-on-the-eight-clock) separately gives the exact 12 in the tested binary factor. On the first wild layer use the [exact p-digit bound and finite branch census](https://github.com/eliottcassidy2000/math/blob/5f0bba9dc1133e43b06d80dc804c34109c9caa24/research/rule90_first_wild_clock_exact_finite_lift_counts_20261214.md), not this formula.

## Keep the primitive valuation on the relative rail

Work on one unramified tame factor O, with fraction field K. Write K_s=K(ζ_(p^s)), E=D/p, f=φ(D), and let x=U(ζ_D), with ν=v_p(x). We consider the zero-augmentation branch; the existing unit bound already suffices at this r. A zero augmentation residue forces the actual augmentation to vanish modulo p^r. Iterating gives ν>=r/D. We want ν>=D/f=p/(p−1).

The key extra restriction is that if ν<p/(p−1) then **ν is in (1/φ(E))Z**, the *lower* field's valuation lattice. The approximate equation implies x^p agrees modulo p^r with a lower-field value (apply tame Frobenius to U(ζ_E)). For odd p take a generator τ of Gal(K_s/K_(s−1)), sending ζ_D to ζ_p ζ_D. It fixes ζ_p since s>=2. The ratio τ(x)/x satisfies
`v_p((τ(x)/x)^p−1) >= r−pν.`
Factor against all p-th roots of unity. The nearest root ξ has distance valuation at least r−pν−1, since the other distance valuations sum to at most v_p((Z^p−1)' at ξ)=1. Here r>p·p/(p−1)+2: at the smallest width p² the proposed r=p²+1, already large enough for p>=3. Thus τ(x) differs from ξ x by strictly more than ν+1 in valuation. Iterating τ preserves that accuracy, and the character projector (1/p)Σ ξ^(−j)τ^j changes x by a term of valuation strictly above ν. The projected value is nonzero with valuation ν. It is in a single eigenspace ζ_D^k K_(s−1), which forces ν to belong to the lower lattice.

For p=2 avoid losing the projector digit at very small s. Write x=A+ζ_D B in the free integral basis over the lower field. Squaring and comparing its odd component with a lower-field value gives 2AB divisible by 2^r. Since r>=5 and ν<2, at least one of A,B has valuation <2, and both cannot have valuation <2. Their valuations differ, so the smaller equals ν and belongs to the lower lattice. This proves the same restriction.

## Apply the seam exactly once

Because r/D > (D−p)/f, there is no point of (1/φ(E))Z from r/D through, but not including, D/f. Thus the primitive evaluation has uniformizer valuation at least D=f+E. For the lower clock, use Hadamard's existing divisibility bound with e=2: r>=2E+(E−1)/(p−1), since the difference equals (p−1)E−p>=0. Its lower projection is therefore divisible by p². Dividing the two evaluations by p makes both vanish at their common seam: the primitive side still has at least E uniformizer digits. The integral U itself is divisible by p. This recognizes the only exact zero-augmentation seed, namely zero. Recombine all tame factors as usual.

The two budgets are independent: the relative Galois eigenspace prohibits otherwise legal valuation fractions, while the overlap still costs its uniformizer digits. This is a finite integral carrier test. It neither identifies the live fold's hot address nor constructs absolute shtuka descent.

## Odd-prime refinement: peel all relative rails and stop at D

[Shannon's binary proof](https://github.com/eliottcassidy2000/math/blob/75d5e442923e9cb8bee3cff3fe97f1fec8a13d88/research/rule90_binary_clock_zero_branch_three_halves_upper_bound_20261214.md) peels successive relative rails down to the quarter-clock and gives the stronger large-width binary bound 3D/2+1. For odd p the same idea peels down to the first p-clock. Specifically, on the zero-augmentation branch **r>=eD forces U divisible by p^e** for any integer e>=1 and odd p. The seed test therefore stops by **D**; an independent D+1 seed-level primitive-descent proof was [given by Hadamard](https://github.com/eliottcassidy2000/math/blob/33bca51beb92c42713e05cc3583259f3f5877f7a/research/rule90_near_sharp_zero_clock_recognition_primitive_valuation_descent_20261214.md). The statement here tracks any requested output digit e, not just the seed. This is within s digits of [Neményi's odd-prime false-lift witness](https://github.com/eliottcassidy2000/math/blob/945d8143717bc251b118971169e9da7f8b6adfe8/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md) at D−s.

Induct on s, with the first-wild result as base: divisibility by p^e there requires primitive valuation at least e(p−1)+1 in its own uniformizer, forced already at precision ep. For s>=2 the lower clock is divisible by p^(e+1) by induction, since (e+1)D/p<=eD. As before the primitive side suffices if its valuation c in p-digits is at least e+1/(p−1), exactly the seam threshold. Otherwise iteration of sigma forces
`e <= c < e+1/(p−1).`
We show c lies in (1/(p−1))Z, a contradiction.

Suppose the primitive x is known to absolute precision M near ζ_D^b y, with y in K_d, d>=2, v_p(y)=c, and M−c>1/(p−1). Start with y=x and infinite M at d=s. To peel from d to d−1 put ell=s−d+1 and L=p^ell. Raising to a p-th power increases a sufficiently high relative precision by one, from the binomial theorem (valid for relative precision >1/(p−1)). The monomial factor to the L-th power belongs to K_(d−1). Thus y^L is close to that lower field with relative accuracy at least `min(r−Lc, M−c+ell)`, by the iterated congruence on x. If tau generates the relative degree-p Galois group, the ratio tau(y)/y is therefore within precision
`N=min(r−Lc−ell, M−c)`
of an L-th root of unity ξ, by the derivative argument above. Since N>1/(p−1), this root is Galois-invariant over K_d (all distinct p-power roots differ with valuation <=1/(p−1)), and its norm to K_(d−1) is one, by the same separation and the fact that tau(y)/y has norm one. On roots of unity in K_d, tau acts by exponent 1+p^(d−1). For odd p its norm exponent is p modulo p², hence the roots of norm one are exactly μ_p. The normalized order-p projector from the preceding proof now replaces y by a single relative rail with precision loss at most one. Absorb its ζ_(p^d)^j into the named ζ_D^b. The new relative accuracy is at least `min(r−Lc−ell, M−c)−1`.

To justify every step, L<=D/p, ell<=s−1 and r>=eD give r−Lc−ell > D/2+1−s (use p>=3 and e>=1). At most s−1 successive peels lose a digit each. Even at the end accuracy is >D/2+2−2s>=5/2, since D>=3^s and s>=2. This exceeds both the root-separation threshold and the precision needed to preserve valuation under projection. At K_1 the valuation is a multiple of 1/(p−1), forcing c=e. For r>eD this is already impossible. At the boundary r=eD, project to the first wild subclock. Its primitive value has p-adic valuation eD/p, by x^(D/p) congruent to it mod p^r up to tame Frobenius. Its pth power differs from the augmentation's pth power by valuation exactly r. But the [first-wild augmentation-ideal criterion](https://github.com/eliottcassidy2000/math/blob/5f0bba9dc1133e43b06d80dc804c34109c9caa24/research/rule90_first_wild_clock_exact_finite_lift_counts_20261214.md) needs r+1/(p−1), contradiction. This combines the boundary arguments of [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/073dc802e9459c0e7eac38a8c102933b02f02909/abstract-concepts/rule90-zero-clock-kummer-half-integral-terminal-bound.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/1f9377378d01c1811829e991c85cddffa717e7ce/research/rule90_binary_zero_clock_three_halves_stopping_bound_20261214.md) with the arbitrary e-digit induction. Recombining tame factors gives the same sufficient width-dependent result for arbitrary odd p on cyclic clocks. No conclusion about local-to-global descent follows from this single-place classification.

## Matching scale for any requested output precision

The arbitrary-digit statement has a lower bound on the same scale. Generalizing the [augmentation-only construction](https://github.com/eliottcassidy2000/math/blob/945d8143717bc251b118971169e9da7f8b6adfe8/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md), prescribe constant value p^(e p^(s−j)) on the primitive shell of order p^j. In the inverse Fourier expansion the top shell contributes p^(e−1) times the integral primitive projector multiplied by p. That result is nonzero modulo p^e. Every lower shell is divisible by p^e at odd p: at distance k>=1 from the top, the denominator costs at most k+1 and e(p^k−1)>=k+1. Thus the whole input is integral but has a nonzero e-th digit. Only the augmentation fails comparison, and returning its scalar defect to the full lattice costs exactly s digits. The input therefore passes precision **eD−s** while not vanishing mod p^e.

Combined with the odd-prime upper bound, this brackets the least precision forcing a zero-augmentation approximate solution to vanish modulo p^e between **eD−s+1 and eD**, uniformly in e. The uncertainty is at most s−1 digits, rather than a fraction of the clock size.

## Parameter checks

These checks verify the cutoff arithmetic across 56 parameter pairs, not the local field argument.

```js
function test(p,s){
 const D=p**s,E=D/p,old=D+(D-1)/(p-1),r=old-p,ell=2*E+(E-1)/(p-1);
 if(r<ell||r<=(p*(D-p))/(p-1)||r/D>=p/(p-1))throw Error("cutoff arithmetic");
 if(p>=3&&r<=p*p/(p-1)+2)throw Error("projector precision");
 if(p===2&&r-1<4)throw Error("binary product");
 return [p,s,D,r,old,ell];
}
let n=0;
for(const p of [2,3,5,7,11,13,17,19])for(let s=2;s<=8;s++){test(p,s);n++;}
console.log({n,rows:[[2,2],[2,3],[2,4],[3,2],[3,3],[5,2]].map(([p,s])=>test(p,s))});
```
