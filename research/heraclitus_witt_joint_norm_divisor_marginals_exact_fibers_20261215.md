# Joint intermediate-field norms down to the residue digit

This extends the [unequal power/norm-budget calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b9b72a90d76a1109a298483cb53b89b1aa5aaa75/sources/witt-scalar-return-unequal-power-and-norm-budgets.md) from one norm to many possibly incomparable intermediate fields. The concurrent [multiple-norm power-ball result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5898061c9f0adf604fa9f3c030e0baf60b841d79/sources/witt-multiple-intermediate-norms-exact-unequal-fibers.md) and [divisor-profile proof](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md) obtain the deep correction count. Here the additional result is a direct pairwise compatibility test and exact fiber count for arbitrary unit targets all the way down to the residue digit, when no power restriction is imposed. The proof never takes logarithms of shallow units. The distinction between prescribing a scalar return and lifting a projective frame is retained.

Let L/F be unramified of degree h, with residue size q at F, uniformizer π, and intermediate field F_d of degree d for each divisor d of h. Prescribe N_(L/F_d)(u)=λ_d mod π^(ℓ_d), for finitely many d and positive ℓ_d. Take M≥max ℓ_d. For each pair d,e the norms of their prescribed targets to F_g, g=gcd(d,e), must agree modulo π^min(ℓ_d,ℓ_e). **These conditions suffice.** If they hold, the number of u modulo π^M equals

```text
 (q^h−1) / lcm_d(q^d−1)  ×  q^[sum_(j=1)^(M−1) (h−R(D_j))],
 D_j = {d : ℓ_d > j},
 R(D) = sum_{m | d for some d in D} φ(m).
```

The lcm of an empty family is 1 and R(empty)=0. The formula is insensitive to how deep the base F happens to be ramified; L/F must remain unramified.

## Why the shared information is exactly on the gcd fields

At the residue stage, pick one generator of the large residue field's multiplicative group and transport it to each subfield by the norm. Norms on its exponents become ordinary reductions modulo q^d−1. The generalized CRT applies, since gcd(q^d−1,q^e−1)=q^g−1. This gives precisely the displayed residue factor.

For deeper stages, replacing u by u(1+π^j z) changes its norm's jth layer by Tr_(L/F_d)(z mod π). This follows by multiplying the conjugates (all cross terms have valuation at least 2j). Thus the needed jth corrections must have consistent traces on the pairwise intersections. Prove sufficiency and rank as follows.

Take a normal element of the large finite field. Its trace to each intermediate field is normal: its conjugates sum disjoint blocks of the original normal basis. In these bases the trace to degree d simply sums coordinates over congruence classes mod d in Z/h. Write the index set as a product of its primary cyclic sets by CRT. For one primary coordinate of size l^a, the marginal to l^b sums over the omitted higher digits. It has a compatible section that inserts zero in higher digits of the *index*, keeping coefficients only on these representatives. This splits the chain of free modules into increments of dimensions 1 and l^b−l^(b−1) for b>0, since the projections onto these sections are nested and split. The tensor of the increments is indexed by m|h with dimension φ(m). The marginal to degree d reads exactly the increments m|d; it discards all others, and further marginalization simply drops more increments. Pairwise overlap compatibility therefore says exactly that whenever two targets read a common increment, they assign it the same value. Assign those values and leave every other increment free. The joint map has rank R(D) over the residue field, with no division by h (in particular also when p|h).

At each j, start from a representative already passing all lower tests. Compare its norm with each still-active target: the ratio is 1 modulo π^j. Their required corrections have compatible traces by the pairwise norm condition and transitivity, so they extend by the preceding argument, with exactly q^(h−R(D_j)) ways. Induction proves existence and the exact product. Passage to exact targets follows by compatible lifts and completeness when all pairwise conditions hold exactly.

## Inside one scalar power seed

In the setup of the linked scalar theorem, impose u^n=1 mod π^k, let J=floor(e/(p−1))+1, t=vπ(n), and r=max(J,k−t). In any seed passing the power condition and the norm tests through J, power-compatible candidates form a single coset u₀ U_r(L), where U_r=1+π^r O_L. First check every target against N(u₀) through min(r,ℓ_d). Divide by those reference norms. Then the very same joint norm theorem applies to the remaining principal-unit target increments starting at j=r, giving
```text
 q^[ sum_(j=r)^(M−1) (h−R({d:ℓ_d>j})) ]
```
per surviving seed if the pairwise norm compatibilities hold. The count follows directly from the same digit lift; all lower digits are already fixed, so no residue factor is inserted. If every λ_d is an n-th root of unity, and the seed already matches every λ_d through J, all their pairwise norm compatibilities are automatic: the two restrictions differ by torsion in the torsion-free U_J. For r>J the seed contains an exact root by the single-power theorem, so its norms agree with the targets exactly by the same argument. Thus increasing the norm budgets will not remove a genuine scalar-return seed in that case or when r=J, but will change its fiber size. Arbitrary prescribed unit targets do not enjoy this automatic property.

Example: h=30 at q=2, k=4, n=2, r=3, and targets 1 of degrees 6, 10, 15 at precisions 5, 4, 6. The digit ranks after r are 22, 18, 15 respectively. The seed of 1 has exactly 2^35 visible corrections modulo 2^6. Simply adding target degrees would overcharge, even if all targets agree because they equal 1. Conversely arbitrary norms to the degree-two and degree-three subfields of a degree-six extension can pass separately at depth two yet fail jointly: choose a principal-unit target at the degree-two field whose first digit has nonzero trace to F, and choose 1 in the degree-three field.

## Scope and independent check

At two independent primary indices this is the row/column margin test for a matrix: equal total is exactly the common lower-dimensional trace. Higher arity requires all pairwise common margins, not a tensor product of counts. Unlike positive integer matrices, these are signed or residue-valued coordinates and the linear sections are unconstrained by positivity. Unlike the marked S-unit global problem, every assertion here is local in one unramified field; there is no archimedean height or geometric descent. The [original Lean caller](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-13/src/P/M57077.lean#L16-L23) is a local frame-completion call, not this joint norm theorem.

The replay compares the divisor formula with direct elimination on the congruence-class trace rows in 15,888 finite-field fixtures, including residue characteristics dividing h:
```js
function check(){
function phi(n){let k=0;for(let i=1;i<=n;i++)if(gcd(i,n)==1)k++;return k;}
function gcd(a,b){while(b){const t=a%b;a=b;b=t;}return a;}
function rank(h,D,p){
const B=[];for(const d of D)for(let c=0;c<d;c++){
 const v=Array.from({length:h},(_,j)=>j%d===c?1:0);
 for(let j=0;j<h;j++)if(v[j]){
  if(B[j]){const z=v[j];for(let i=j;i<h;i++)v[i]=(v[i]+p*p-z*B[j][i])%p;}
  else{let a=1;while(a*v[j]%p!==1)a++;for(let i=j;i<h;i++)v[i]=v[i]*a%p;B[j]=v;break;}
 }
}
return B.filter(Boolean).length;
}
let total=0;
for(const h of [6,8,12,15,18,24,30,36,60]){
const div=Array.from({length:h},(_,i)=>i+1).filter(i=>h%i===0);
for(let k=0;k<(1<<div.length);k++){
const D=div.filter((_,i)=>(k>>i)&1),d=div.filter(c=>D.some(x=>x%c===0)).reduce((s,c)=>s+phi(c),0);
for(const p of [2,3,5]){if(rank(h,D,p)!==d)throw [h,D,p,d];total++;}
}
}
return [total,rank(30,[6,10,15],2)];
}
console.log(check());
```
