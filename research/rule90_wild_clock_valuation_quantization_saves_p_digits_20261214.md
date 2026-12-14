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
