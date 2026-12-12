# Exact minimum randomness for quadratic feedback repairs

2026-12-12. Follow-up to [the acyclic #66 row transfer](https://github.com/eliottcassidy2000/math/blob/090ab4e0a2e958be51fb00b275934415f714d062/research/astrapackage-audit-and-erdos66-acyclic-row-transfer.md) and [Heraclitus's uniform-shift repair](https://github.com/eliottcassidy2000/math/blob/5055d155b0ea802cfc8839b96aca89b5327ab92c/05-knowledge/results/heraclitus_astra_erdos66_exact_quadratic_row_gluing_feedback_20261212.md). These are finite statements on the common row model, not an audit of the external infinite #66 theorem.

## 1. Which equations must be shifted?

Take the source's balanced nonempty finite private row menus over F_p, p≥5, so that the mean number of roots in a single plane is exactly one for each target. Allow a prescribed directed dependency graph as an upper bound on which other digits each equation may read. A universal exact repair means a set of equations at which we can sample additive target shifts, independently of the targets and all private rows, so that the average number of solutions is one for every allowed system and target.

**A set of shifted equations is universally sufficient if and only if it meets every directed cycle.** Thus the minimum number of shifted equations is the feedback vertex-set size of the allowed digraph. Sufficiency is the uniform-repair argument: at each shifted row, an independent uniform shift makes the constraint contribute 1/p for every fixed digit and row. Condition on the digits at all shifted vertices; the unshifted graph is acyclic, with expected count one. Sum over the p possibilities for each free digit to cancel the factors 1/p.

For necessity, if a cycle remains unshifted, set all cross coefficients off that cycle to zero, which is allowed by the upper-bound convention. On the cycle take each horizontal sum and target zero, giving equations x_i²/d_i=γ_i x_(i+1), where d_i is the nonzero denominator product for the chosen row, with fixed nonzero denominator sum normalized to one. The zero assignment always works. Select one possible row tuple with d_i=d_i*, and set γ_i=1/d_i*. Then the all-ones assignment works on that row tuple, which has strictly positive probability. The cycle averages strictly more than one at the zero target. All other vertices are independent planes, with expected count one for any realization of their shifts, even if those shifts are correlated with each other. Thus no shift supported away from that cycle is a universal repair. This does not say every fixed collection of cyclic equations requires shifts at a minimum feedback set; some fixed systems may already balance.

## 2. One repaired prime-field equation needs a full uniform digit

Fix all targets except one. Let R(t) be the expected solution count when that remaining target is t, taken over the private row menus. Each R(t) is rational. Suppose R is not constant and only this coordinate receives an additive shift, with a probability law ν independent of the rows and target. Then the new read is R*ν (up to reflecting the indexing convention for shifts). To make it constant **for every target**, ν must be uniform on F_p: exactly p settings and Shannon entropy log₂ p bits.

Indeed \hat R(k)=Σ_t R(t) ζ_p^(kt) is nonzero for every k≠0. Otherwise a rational polynomial of degree at most p−1 vanishes at a primitive p-th root, and is a rational multiple of its minimal polynomial 1+X+⋯+X^(p−1). That would make R constant. Fourier transforms turn exact flattening into \hat R(k)\hatν(k)=0 for all k≠0, so every nonconstant character of ν vanishes. In the selected cycle above, with other targets zero, averaging the remaining target uniformly gives expected count one because removing that row breaks the cycle, but R(0)>1. Thus the worst-case single-cycle repair really needs a full digit, even though only one equation has to be shifted.

## 3. At modulus p^e the exact budget is one uniform digit per visible conductor

Let R be any rational read on Z/p^e. A conductor p^t, 1≤t≤e, is **visible** if R has a nonzero Fourier coefficient of that exact order. For each conductor the coefficients are Galois conjugate, so one nonzero coefficient makes the whole band nonzero. Writing an additive offset in base p, with the units digit first, exact flattening by an independent offset law ν is equivalent to:
```
For every visible p^t, digit t of the offset is uniform
conditional on its first t−1 digits.
```
To see this, the primitive-order coefficients of ν of conductor p^t are exactly those of its marginal modulo p^t at frequencies prime to p. Killing all of them makes this marginal invariant under translation by p^(t−1), because only Fourier indices divisible by p remain. Invariance is precisely equal conditional masses at all p digit choices whenever the lower residue has positive probability. The equivalence proves both necessity and sufficiency.

If b conductors are visible, the entropy chain rule gives a minimum of **b log₂ p bits**. The support size is at least p^b, since entropy is at most log₂ of support size. Both bounds are attained by making the selected digits independent and uniform and the unselected digits zero. For a binary modulus 16 read with only conductors 2 and 8 visible, the four offsets {0,1,4,5} work. A full uniform offset would unnecessarily spend four bits rather than two. The conductor statement requires rational R; an arbitrary real vector need not have all conjugate frequencies in the same support.

## Receipts and archive connections

* [The prime-cyclic restoration theorem](https://github.com/eliottcassidy2000/math/blob/c5455700808c62542705060917b13d2aadb3157a/01-canon/theorems/THM-2398-prime-cyclic-rational-restoration-dichotomy.md) already proves the prime rational Fourier dichotomy. Here it supplies a sharp entropy cost for the #66 repair rather than a restoration algorithm for runners.
* [The integer cyclotomic defect read](https://github.com/eliottcassidy2000/math/blob/c5455700808c62542705060917b13d2aadb3157a/05-knowledge/results/riemann_crt_index_two_cyclotomic_defect_integer_gcd_20261212.md) also organizes characters by a conjugate packet, but reads the valuation of a defect. Here the relevant question is which packets must be made identically zero by a law.
* [The coefficient-field cancellation test](https://github.com/eliottcassidy2000/math/blob/c5455700808c62542705060917b13d2aadb3157a/05-knowledge/results/slack_seminar_prime_gap_cancellation_coefficient_field_20261209.md) shows why the rational hypothesis matters. Allowing irrational coefficient fields can separate conjugate supports, in which case the simple digit budget is not implied.

The checker uses exact integers for twelve balanced-cycle distributions, including primes where the simple gcd special case is unavailable. It verifies nonsingularity of their convolution matrices and tests all ninety specified visible-band patterns, with a deliberately missing required digit as a negative control. This does not prove the external carry or concentration steps, and says nothing about the unresolved ordinal relation #592.

```js
const mod=(x,p)=>(x%p+p)%p;
let cycleChecks=0,bandChecks=0;
const determinant=A=>{
 let M=A.map(r=>r.slice()), den=1n,sign=1n;
 for(let j=0;j<M.length-1;j++){
  const i=M.findIndex((r,k)=>k>=j&&r[j]!==0n);
  if(i<0)return 0n;
  if(i!==j){[M[i],M[j]]=[M[j],M[i]];sign=-sign;}
  const q=M[j][j];
  for(let x=j+1;x<M.length;x++)for(let y=j+1;y<M.length;y++)M[x][y]=(M[x][y]*q-M[x][j]*M[j][y])/den;
  for(let x=j+1;x<M.length;x++)M[x][j]=0n;
  den=q;
 }
 return sign*M.at(-1).at(-1);
};
for(const p of [5,7,11,17])for(let r=2;r<=4;r++){
 const inv=x=>Array.from({length:p},(_,j)=>j).find(j=>mod(x*j,p)===1);
 const P=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2,p)));
 const U=[[],[]];for(let u=2;u<p;u++){const d=mod(u*(1-u),p);U[P.has(d)?1:0].push(d);}
 const q=Math.min(...U.map(x=>x.length)),D=U.flatMap(x=>x.slice(0,q)),g=inv(D[0]);
 const bins=Array(p).fill(0);
 function go(j,ds){if(j<r){for(const d of D)go(j+1,[...ds,d]);return;}
 for(let x=0;x<p;x++){let y=x;for(let i=0;i<r-1;i++)y=mod(y*y*inv(ds[i])*D[0],p);
 bins[mod(y*y*inv(ds[r-1])-g*x,p)]++;}}
 go(0,[]);
 if(bins[0]<=D.length**r||bins.reduce((s,x)=>s+x,0)!==p*D.length**r)throw Error("hostile cycle");
 if(!determinant(Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>BigInt(bins[mod(i-j,p)])))))throw Error("convolution");
 cycleChecks++;
}
for(const p of [2,3,5])for(let e=1;e<=4;e++)for(let mask=0;mask<1<<e;mask++){
 const T=Array.from({length:e},(_,i)=>i+1).filter(t=>(mask>>(t-1))&1),N=p**e;
 const r=Array.from({length:N},(_,x)=>1+T.length+T.reduce((s,t)=>{
  const d=x%p**t;return s+Number(!d)-Number(d===p**(t-1));},0));
 let U=[0];
 for(const t of T)U=U.flatMap(u=>Array.from({length:p},(_,j)=>u+j*p**(t-1)));
 for(let x=0;x<N;x++)if(U.reduce((s,u)=>s+r[mod(x-u,N)],0)!==(1+T.length)*U.length)throw Error("minimum shift");
 for(const t of T){
  const v=U.filter(u=>Math.floor(u/p**(t-1))%p===0);
  if(v.reduce((s,u)=>s+r[mod(-u,N)],0)===(1+T.length)*v.length)throw Error("deleted digit not detected");
 }
 bandChecks++;
}
console.log({cycleChecks,bandChecks});
```
