# The fixed Roth slope has a tunable hidden defect at simple roots

[Fourier's two-coordinate comparison](https://github.com/eliottcassidy2000/math/blob/35268d675e231f311073046dc9eafc1bb9f14051/research/roth_repaired_slope_two_coordinate_frobenius_defect_20261215.md) finds a first possible hidden order p−r at a simple rational unit root. Here are **all** possible orders for a fixed monomial repair, and an explicit way to choose them without changing its normalized slope read at any unit point. The tuned **powered** marks stay within the original outer window. No claim is made that the ordinary-coefficient comparison itself is a released row.

## Root-order classification, including when the first defect vanishes

Write D=t∂_t, L=Df/f, U=DH for the first carry. Suppose rational polynomial multipliers A_j, 1≤j≤r≤d, satisfy
```
Σ A_j D^j L = γ t^B    (γ ≠ 0).
```
Work at a good odd prime p>r+1 with squarefree reduction, nonzero γ, and unit denominators. Put
```
R_pow = U + Σ A_j(t)^p D^j U,
R_ord = U + Σ A_j(t) D^j U = U − γ t^B f(t)^p .
```
At a simple rational unit root a, put v=t−a. The leading term of D^j L is (−1)^j j! a^(j+1) v^(−j−1). Hence D^j U=−f^p D^j L has order exactly p−j−1. In addition A_j(t)^p=A_j(a)+O(v^p). Reducing the repair identity multiplied by f^(r+1) at the root shows **A_r(a)=0**, since only D^r L has its highest pole there.

If j* is the largest index with A_j(a)≠0, this implies j*≤r−1. Then
```
ord_a(R_pow−R_ord) = p−j*−1
lead = (−1)^(j*+1) j*! a^(j*+1) f′(a)^p A_(j*)(a).
```
No other term has that order: lower j are less singular, and multipliers vanishing at a bring at least p extra powers. If every A_j(a)=0, then **the order is exactly p**, with leading coefficient γ a^B f′(a)^p, supplied by −(R_ord−U). Thus the possible orders are p−r,…,p−2 and p itself; **p−1 never occurs** for this normalized monomial comparison. For r=1 only p occurs. The case j*=r−1 recovers the leading order p−r: differentiating the repair identity relates A_r′(a) to A_(r−1)(a).

## Choose the lower root values explicitly without changing the repair identity

Over Q let q=f/t^u, with u its initial axis exponent, so q has nonzero constant. Put N_j=f^(r+1)D^jL. At the roots of q, N_r is a unit in Q[t]/(q); each N_j for j<r vanishes there. Given any integral representatives C_j modulo q for j<r, choose h_j of degree less than deg q representing
```
h_j ≡ (C_j−A_j)/N_r mod q .
```
Change the representatives by the exact syzygy
```
Ã_j = A_j+h_j N_r      (j<r),
Ã_r = A_r−Σ_(j<r) h_j N_j .
```
Every cross-term cancels in Σ Ã_j D^j L. The new lower multipliers have values C_j at the roots and the top one still vanishes there. This changes the formal powered comparison without changing its ordinary identity, finite-field value at any unit point, or the shared unit derivative of the repaired carry on those points. It gives the following concrete choices:

- Set all C_j=0 to make every simple unit root have order exactly p.
- Set only C_s=1 for any 1≤s≤r−1 to give each simple unit root order p−s−1.
- More generally each rational root factor may get its own values by ordinary CRT over Q; conjugate roots must have equivariant prescriptions.

This is not a statement that every coefficient of the two-coordinate defect can be set independently, and leaves the prime-dependent constant of the carry unchanged as a separate problem.

## At a nonroot there is a different, exact first-defect test

Fix a rational unit slope a with f(a)≠0, and write R_j=D^j L. The first hidden scalar of Fourier's chart, after dividing by the common f-power, is −Σ (∂ₜA_j)(a) R_j(a). For an arbitrary polynomial syzygy C with Σ C_j R_j=0, its change is
```
−Σ C′_j(a) R_j(a) = Σ C_j(a) R′_j(a).
```
The vector (R_j(a)) is nonzero by the repair identity. Values of polynomial syzygies at a span its whole perpendicular space: choose a live pivot index i and use the polynomial syzygies N_i e_j−N_j e_i for j≠i. So the hidden scalar at this **fixed nonroot** can be prescribed while keeping the visible identity if and only if (R′_j(a)) is not proportional to (R_j(a)). Equivalently, at least one two-by-two Wronskian is nonzero there. To keep an already prescribed root profile, multiply the chosen syzygy by q; q(a)≠0, so the same criterion remains necessary and sufficient (with a larger degree allowance). This is an algebraic independence criterion, not a blanket source-height or unchanged-cap claim for arbitrary chosen values.

## Denominators and outer charge

The recipe may be kept over Q with one fixed, already-unit denominator. At nonzero roots,
```
N_r ≡ (−1)^r r! (t f′)^(r+1) mod q .
```
Use an integer two-polynomial Bézout identity between q and t f′ to invert that power and take ordinary polynomial remainders modulo q. The denominators divide powers of the leading coefficient of q, the resultant Res(q,t f′), and r!. At every original eligible prime where f has full marked degree and squarefree reduction, these are units, since q then has nonzero roots and no repeated factors. An integral recipe is obtained by clearing those denominators, including scaling the base carry coefficient; dividing evaluations back by this unit recovers the stated normalization. This step adds no new prime exclusion to an already unit base repair.

In standard degree bounds deg N_j≤(r+1)d, so the new common multiplier degree is at most max(M,(r+2)d−1), where M was the old common degree. In particular for r≤d and the existing linear or quadratic-support repairs, it is bounded by d²+2d−1. The entire compensated derivative has effective order at most r+1≤d+1. These are no larger than the [general combined-mark bounds already paid by the original outer window](https://github.com/eliottcassidy2000/math/blob/main/research/roth_fixed_axis_bezout_repair_as_one_original_terminal_row_20261215.md). Thus changing this hidden local root profile is compatible with the paid powered marks, not just a formal gauge after evaluation. As in the [selector blocker analysis](https://github.com/eliottcassidy2000/math/blob/b7e25e903fcd1a3981925baafc8766ade218b95a/research/roth_fixed_axis_repair_selector_blocker_exact_height_budget_20261215.md), eligibility of the original repair is checked separately from merely fitting a row.

For a small example take any r=2 repair of a squarefree form. It has only two possible orders over simple unit roots, p−2 or p, and the syzygy chooses which by changing just A₁ modulo q. This is a different question from the [whole-torus root-report degree](https://github.com/eliottcassidy2000/math/blob/1b28317988a537dc4b5297d8154ce06c6c5c15e1/research/roth_fixed_axis_root_gate_exact_fourier_degree_binomial_extremizer_20261215.md): the values seen by that report are unchanged by this entire tuning.

Optional replay checks 2,169 exact syzygy/profile cases on binomials, including every possible nonzero lower representative and the case with none. The normalized root polynomial is evaluated only through degree r+1, before any varying coefficient's Frobenius term could contribute.
```js
console.log((()=>{
let count=0;
for(const p of [7,11,13,17,19,23,29,31,37,41,43])for(let d=2;d<=Math.min(10,p-2);d++)for(let r=1;r<=d;r++){
 const m=x=>(x%p+p)%p;
 const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>m((a[i]??0)+(b[i]??0)));
 const mul=(a,b)=>{let z=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]=m(z[i+j]+x*y)));return z};
 const scale=(a,s)=>a.map(x=>m(x*s));
 const D=a=>mul([1,1],a.slice(1).map((x,i)=>m(x*(i+1))));
 const pw=(a,n)=>{let z=[1];while(n--)z=mul(z,a);return z};
 const f=add(pw([1,1],d),[-1]),N=[D(f)];
 for(let j=0;j<r;j++)N.push(add(mul(f,D(N[j])),scale(mul(D(f),N[j]),-j-1)));
 for(let j=0;j<=r;j++)N[j]=mul(N[j],pw(f,r-j));
 const inv=Array.from({length:p},(_,i)=>i).find(i=>m(i*N[r][0])===1);
 for(let pick=0;pick<r;pick++){
  const A=Array.from({length:r+1},(_,j)=>j===1?pw(f,2):[0]);
  if(pick){A[pick]=add(A[pick],scale(N[r],inv));A[r]=add(A[r],scale(N[pick],-inv));}
  const F=A.slice(1).reduce((s,a,j)=>add(s,mul(a,N[j+1])),[0]);
  const target=scale(mul(pw([1,1],d),pw(f,r+1)),-d*d);
  if(add(F,scale(target,-1)).some(x=>x))throw Error("gauge");
  const G=A.slice(1).reduce((s,a,j)=>add(s,scale(N[j+1],a[0])),[0]);
  const V=add(F,scale(G,-1)),k=V.findIndex(x=>x);
  if(k!==(pick?r-pick:r+1))throw Error("profile");
  count++;
 }
}
return count;
})());
```
