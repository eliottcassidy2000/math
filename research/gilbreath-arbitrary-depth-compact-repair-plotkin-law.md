# Compact binary Gilbreath repair at arbitrary depth

The [width-q cycle calculation](https://github.com/eliottcassidy2000/math/blob/6e5481dbf5d013f8e2d2e121be1b52c3a0e856b0/research/gilbreath-interior-plateau-compact-lift-and-cyclic-repair.md) treats q−1 XOR folds for dyadic q. Arbitrary depth d has an exact weighted repair algorithm taking **linear time in the dyadic quotient size**. The worst unweighted repair cost is exactly **the largest power of two not exceeding d**, independently of the total output length.

## The dyadic quotient retains precisely the obstruction

Model the two-level portion by a binary sequence after the first fold, or by a first two-level input with its height fixed. A finite output Laurent polynomial Y has a finite-support ancestor after d XOR folds iff (1+X)^d divides Y (the spatial origin merely multiplies by a monomial). For any power of two n≥d, take the XOR of output sites in each residue class modulo n, giving a vector a of length n. Since X^n−1=(1+X)^n over F₂, the obstruction is exactly membership in
```
C(n,d) = { binary polynomials of degree < n divisible by (1+X)^d }.
```
When outputs can be edited at named sites with nonnegative prices, use the cheapest permitted site in each class as its flip cost; two flips in one class never improve the charge. If a class cannot be edited, a finite penalty larger than the sum of all feasible prices represents that restriction: a cost exceeding that sum certifies infeasibility.

## One recursive call per level

Split n=2m and polynomial A+X^m B. Since X^m=1+(1+X)^m, it equals (A+B)+(1+X)^m B.

* If d≤m, only A+B must lie in C(m,d). Pair the corresponding low/high coordinates. The reduced target bit is their XOR, and changing it costs the cheaper coordinate flip. Choose that actual site when lifting the repair.
* If d>m, one must have A=B, and their common half must lie in C(m,d−m). For each pair compute the cost of putting both at zero and both at one. Pay the smaller as a baseline and use its bit as the reduced target, with flip price equal to the cost difference. Lift the chosen common bit to both positions.
* Depth zero costs zero. At d=n only the zero word is legal, so pay for every marked target bit.

The widths sum to less than 2n, giving the linear bound including back-substitution. This is an exact change of coordinates for the named edit problem: the low coordinate is XOR, the high coordinate retains the common state and the real cost. There is no independent sign choice at the seam. The halving width supplies a stopping rule for the recursive checker, not self-reference alone.

## Sharp unweighted radius and a sharp separating code

For d≤m the radius equals the smaller code's radius, as every XOR target occurs. For m<d<n let k be the number of unequal coordinate pairs in the target. Each unequal pair costs one whichever common bit is chosen. On the other m−k pairs the common word pays twice its disagreement count. The all-ones word belongs to C(m,d−m), so any word and its complement are both legal, giving at most floor((m−k)/2) disagreements on the equal positions. Hence total cost ≤m. Equality is forced when all pairs are unequal. At d=n the radius is n. Recursion yields exactly 2^floor(log₂ d) for all d≥1. This is a worst-case statement with all residues editable.

The code also has exact nonzero minimum distance 2^ceil(log₂(n/(n−d))) for 0≤d<n: for 1≤d≤m, repeated corresponding singleton bits give distance two and no singleton is legal; for d>m any legal word duplicates a shorter legal word, doubling distance. At d=0 the distance is one. This separates worst repair size from how easily two already-compatible outputs can be distinguished.

For a single isolated plateau of length ℓ the obstruction is especially simple: 1+X^ℓ has root multiplicity 2^v₂(ℓ) at X=1, so after dividing by 1+X the plateau lifts compactly at depth d iff d<2^v₂(ℓ). This recovers the endpoint match at d=q−1 and extends it to every intermediate depth. These are binary two-level laws, not an assertion that arbitrary corrected words can occur at the prime wall.

## Exact small replay

```js
const repair=(a,w,d)=>{
 const n=a.length;if(!d)return 0;if(d===n)return a.reduce((s,b,i)=>s+b*w[i],0);
 const m=n/2,b=[],v=[];let base=0;
 for(let i=0;i<m;i++)if(d<=m){b.push(a[i]^a[i+m]);v.push(Math.min(w[i],w[i+m]));}
 else {
  const c0=a[i]*w[i]+a[i+m]*w[i+m],c1=(1-a[i])*w[i]+(1-a[i+m])*w[i+m];
  base+=Math.min(c0,c1);b.push(+(c1<c0));v.push(Math.abs(c1-c0));
 }
 return base+repair(b,v,d<=m?d:d-m);
};
let checks=0;
for(const n of [1,2,4,8])for(let d=0;d<=n;d++){
 const wt=Array.from({length:n},(_,i)=>1+(i*7+3)%9),ok=[];
 for(let x=0;x<1<<n;x++){
  let z=x;
  for(let j=0;j<d;j++){
   if(!z)break;
   let q=0,p=0;for(let i=n-1;i>=1;i--){p^=z>>i&1;q|=p<<(i-1)}
   if((z&1)!==p){z=-1;break}z=q;
  }
  if(z>=0)ok.push(x);
 }
 let radius=0;
 for(let x=0;x<1<<n;x++){
  const a=wt.map((_,i)=>x>>i&1);
  for(const w of [wt,wt.map(()=>1)]){
   const v=Math.min(...ok.map(y=>w.reduce((s,z,i)=>s+(((x^y)>>i&1)?z:0),0)));
   if(repair(a,w,d)!==v)throw Error("repair");
   if(w!==wt)radius=Math.max(radius,v);checks++;
  }
 }
 if(radius!==(d?2**Math.floor(Math.log2(d)):0))throw Error("radius");
}
if(checks!==4800)throw Error("coverage");
```
