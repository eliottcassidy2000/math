# Full-rank rational affine cancellation is rigid for every odd bank size

Let m≥3 be odd. If 2r+1 rational homogeneous linear forms satisfy

    Σ_(i=1)^(2r+1) L_i^m = 0,

then their span has rank at most r. If it has rank exactly r, the forms are, after permutation,

    (L₁,−L₁,…,L_r,−L_r,0),      L₁,…,L_r independent.

In particular, the Fermat cubic in projective 2r-space has exactly (2r+1)(2r−1)!! rational projective (r−1)-planes. There are **105 rational planes in the seven-coordinate cubic**. Thus for seven affine octahedral indices a full-rank reduction to a ternary quadratic cannot escape the three-pair-plus-singleton form. This does not constrain nonlinear representations, and does not establish Pollock over the integers.

This extends [Cauchy's five-summand cubic result](cauchy_pollock_affine_cubic_cancellation_two_pairs_20261210.md) to every odd bank size, and complements [Parmenides's even-bank polarization result](https://app.slack.com/archives/C0CR5PHT4LR/p1796909850013869), which handles all odd degrees at even equality. The even case also follows from the mixed derivative argument below.

## 1. A rank bound that keeps the marked mixed derivatives

Choose r independent forms among an arbitrary N-slot cancellation, where for this paragraph r is its actual rank. Use these forms as coordinates x₁,…,x_r and write the remaining forms as ℓ_j with coefficient rows u_j. They satisfy

    Σ_j ℓ_j^m = −Σ_i x_i^m.

The remaining coefficient rows must span Q^r: otherwise a nonzero direction in their common kernel would, by directional differentiation of the identity, give a vanishing nonzero linear combination of the distinct monomials x_i^(m−1). This already gives r≤N−r.

Let U be the r by (N−r) matrix whose jth column is u_j, so ker U has dimension N−2r. For a multi-index α of degree m−1 supported on at least two coordinates, apply ∂^α to the identity. The right side vanishes, and the left side is m! Σ_j u_j^α ℓ_j. Thus the vector (u_j^α)_j lies in ker U. By row/column rank equality, the **individual signatures**

    Ψ_m(u_j) = (u_j^α : |α|=m−1, |supp α|≥2)

span a vector space of dimension at most N−2r. This statement is valid without extremality as well. In particular when N=2r every signature is zero, forcing each remaining nonzero form to use just one axis. The r diagonal coefficients then force exactly the opposite pairs.

## 2. One extra slot leaves a single signature line

Now N=2r+1. A zero signature marks exactly the zero vector or an axis. If all signatures vanish, each axis needs at least one opposite contribution. At most one axis can receive two nonzero remaining forms, and that would require a^m+b^m+1=0 for nonzero rationals a,b, excluded by Fermat's last theorem after clearing denominators. Hence each axis gets exactly one opposite form and the final slot is identically zero.

Otherwise all nonzero signatures lie on the same projective line. Their pattern of nonzero entries determines the support of u_j: for each pair i≠k, u_i^(m−2)u_k records whether both coordinates are present. All non-axis forms therefore use the same support S.

For m≥5, ratios of two entries u_i^(m−2)u_k and u_i^(m−3)u_k² recover u_i/u_k whenever both coordinates belong to S. Thus every non-axis form is proportional to one fixed mixed form L. For m=3 and |S|≥3, the same follows using quotients u_i u_k/(u_j u_k) with a third nonzero coordinate. But the coefficient of L^m in the sum of these proportional forms must vanish: for distinct i,k in S, its mixed monomial x_i^(m−1)x_k cannot be offset by any axis form. These mixed forms would therefore need at least two slots, in addition to at least one remaining axis form per coordinate, exceeding r+1. This rules them out.

The only remaining case is m=3 and S is a pair, say {1,2}. Every remaining form is on that two-dimensional side or is an axis outside it. Each of the r−2 outside axes requires at least one remaining form, leaving at most three on the side. Together with x₁,x₂ these make a rank-two cubic cancellation with at most five terms. Pad with zero if needed and apply [Cauchy's binary theorem](cauchy_pollock_affine_cubic_cancellation_two_pairs_20261210.md): the side forms pair exactly, so the only nonzero remaining forms there are −x₁ and −x₂. No mixed form survives. For r=1 there is no mixed case, and the assertion is just the exponent-m Fermat equation.

Thus the classification holds uniformly. The count is obtained by choosing the zero coordinate, then an unordered perfect matching of the other 2r coordinates; the maximal rank makes the resulting subspace uniquely determine both the singleton and the matching.

## 3. Consequence for figural polynomials

For any rational cubic P of nonzero leading coefficient, the cubic term of ΣP(a_i+L_i) vanishes exactly when ΣL_i³=0. Therefore the theorem classifies all maximal-rank rational affine reductions of any such figurate sum. With O(x)=(2x³+x)/3 and seven slots it gives

    O(c)+Σ_(j=1)^3 [2O(a_j)+4a_j u_j²],

where the centers a_j are the pairwise means, and u_j are the independent signed variables shifted by half the corresponding offset differences. Positivity and integral original indices still have to be imposed; a_j may be unequal or half-integral subject to those constraints. This is the full rational affine model at rank three, not the assertion that a fixed common center is best for all integer targets. It explains why the [one-center modular octahedral construction](pollock_octa_seven_one_center_short_box_20261210.md) is one specific member of a forced family rather than a hidden restriction on its quadratic rank.

## Signature replay and archive controls

The replay checks the mixed projective signature rule in small finite fields. When m=3, only the two-coordinate supports can have a nontrivial mixed fiber. With m≥5 the fibers are singletons off the axes. It does not use a finite-field version of Fermat's last theorem.

~~~js
function test(p,n,k){
  const mod=x=>(x%p+p)%p;
  const norm=v=>{const e=v.find(x=>x!==0);if(!e)return null;
    let w=1;while(mod(w*e)!==1)w++;return String(v.map(x=>mod(w*x)));};
  function* multi(j,left,a){
    if(j===n-1){yield [...a,left];return;}
    for(let e=0;e<=left;e++)yield* multi(j+1,left-e,[...a,e]);
  }
  const as=[...multi(0,k,[])].filter(a=>a.filter(Boolean).length>=2);
  const seen=new Map(), repr=new Set();
  for(let z=1;z<p**n;z++){
    const u=Array.from({length:n},(_,i)=>Math.floor(z/p**i)%p);
    const nu=norm(u);if(repr.has(nu))continue;repr.add(nu);
    const support=u.map((x,i)=>x?i:-1).filter(x=>x>=0);
    const sig=norm(as.map(a=>mod(a.reduce((v,e,i)=>v*u[i]**e,1))));
    if((sig===null)!==(support.length===1))throw Error("axis");
    if(sig===null)continue;
    const prev=seen.get(sig);
    if(prev&&(k>=3||support.length>=3||String(support)!==prev))
      throw Error("nontrivial mixed projective collision");
    seen.set(sig,String(support));
  }
}
for(const p of [3,5,7])for(const n of [3,4])for(const k of [2,4,6])test(p,n,k);
~~~

- [Burnside core-kernel quadratic form](https://github.com/eliottcassidy2000/math/commit/97a6840ed6c46620314e2b538faaafb5e6d60c10) suggested recording what rank permits after passing to the kernel. The small kernel here constrains an entire bank of mixed derivatives.
- [Bivariate tournament Eulerian formula](https://github.com/eliottcassidy2000/math/commit/331824a3b71c1860fa38b609089036e0a795176f) gives a caution about specialization: identity of all mixed coefficients is much stronger than cancellation along one line. The proof needs all degree-(m−1) mixed derivatives.
- [Adelic trinomial carry and amoeba split](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968) separates an initial structural constriction from the final field-specific test. Here the signature rank is structural, while the binary cubic and the final remaining duplicate are disposed of over Q.
