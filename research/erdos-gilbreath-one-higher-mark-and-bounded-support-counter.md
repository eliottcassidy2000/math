# The dyadic plateau screen with one arbitrary higher-degree mark

[Cauchy's one-cubic menu](https://github.com/eliottcassidy2000/math/blob/6f1900d24e78c2658c42c94c9e6e357801c005e1/research/cauchy-gilbreath-one-cubic-plateau-counter-spectrum.md) extends to a single occupied address omitting any number d≥3 of bits, with all other occupied addresses omitting at most two. By the [transposed subset-zeta rule](https://github.com/eliottcassidy2000/math/blob/91ef7be6ff0566ab8ed2a5a0723e16643aa222e5/research/erdos-gilbreath-dyadic-plateau-sparse-two-counter-fibers.md), the opposite counter is the weight W of an arbitrary quadratic plus one d-variable monomial. Complementing variables if needed only changes the arbitrary quadratic or the location of the one marked point in those d coordinates.

Put k=m−d for plateau length 2^m. For each 0≤2r≤k and 0≤c≤min(d,k−2r), put s=d−c. The exact possible opposite imbalances 2^m−2W are 2^(k−r) times both signs of:

* Always: |2^s−2|; also 2 if s≥1, and 2^(s−j)±2 for 1≤2j≤s.
* If c>0, also: 2^s; zero if s≥1; and 2^(s−j) for 1≤2j≤s.

Allow imbalance zero independently if k−2r>0. Take the union over r,c. For example, a 32-cell plateau with one quartic address has exact counter menu {2,6,8,10,12,14,16,18,20,22,24,26,30}. Even parity alone invents 0,4,28 and 32. With exterior heights h and 3h and the left counter even, this menu forces apex zero: the first exterior ends at h, and the second reaches h by its second fold and is again h at every later even count. Parity alone allows zero right folds and hence a false apex 2h. This example is a guarantee for a known plateau and marked-address promise, not an actual consecutive-prime witness.

## Slicing and the marked-point correction

Fix the d named variables y and take the quadratic sum over the remaining k variables. Rank 2r gives nonzero sums of magnitude 2^(k−r), supported on an affine slice S of codimension c in y. The allowed codimensions are exactly c≤min(d,k−2r), and an empty slice is possible exactly when the radical is nonzero. This follows by assigning c independent affine pairings with radical directions, or adding a constant unsatisfied pairing to make the slice empty. Completing the square in the nonsingular quotient adds a quadratic sign in y. The supplied arbitrary quadratic in y can independently realize any quadratic on S.

The high monomial flips the sign at just one marked point of the y space. If S misses it, the result is the ordinary quadratic spectrum on s variables (the second line). If S contains it, start with a quadratic Walsh sum and flip that term. A constant gives magnitude |2^s−2|. A balanced quadratic gives magnitude 2. A nonconstant quadratic with nonzero sum has both point signs somewhere, so translating its argument puts either sign at the mark; its magnitudes become 2^(s−j)±2. Every proper affine slice of the relevant dimension is freely placeable, so it can contain or miss the mark when c>0. This proves the menu including the small cases s=0,1. When c=0 the point can never be missed.

**Several marks on a bounded variable set.** More generally replace the single monomial by any fixed Boolean polynomial g on d named variables (for example several cubic marks whose omitted coordinates lie in a small union). For each r,c the exact problem is to scan affine slices of codimension c in those d variables and quadratic perturbations on each slice, evaluating the Walsh sum of g restricted there. Multiply by the same scale 2^(k−r). This divides the problem into a finite named Boolean computation depending only on d and an explicit rank factor depending on the full plateau width. It complements the [signed-path finite phase palette](https://github.com/eliottcassidy2000/math/blob/7e22ee3a26e1f02d4175c52243edb7fac3c8a493/research/erdos-gilbreath-signed-slope-first-holes-ferrers-toggle.md): retaining the set of actual high addresses, rather than just their degree histogram, enables an exact support rule.

## Replay

All quadratic perturbations in each size/type pair with 3≤d≤m≤5 are compared against the formula.

```js
function base(s){
 const W=new Set([Math.abs(2**s-2)]);
 if(s>=1)W.add(2);
 for(let r=1;2*r<=s;r++){W.add(2**(s-r)-2);W.add(2**(s-r)+2);}
 return W;
}
function men(m,d){
 const k=m-d,N=2**m,W=new Set;
 for(let r=0;2*r<=k;r++){
  const h=k-2*r,z=2**(k-r);
  if(h)W.add(N/2);
  for(let c=0;c<=Math.min(h,d);c++){
   const s=d-c,L=base(s);
   if(c){L.add(2**s);if(s)L.add(0);for(let R=1;2*R<=s;R++)L.add(2**(s-R));}
   for(const j of L)for(const e of [-1,1])W.add((N-e*j*z)/2);
  }
 }
 return [...W].sort((a,b)=>a-b);
}
function brute(m,d){
 const masks=[],special=(1<<d)-1;
 for(let i=0;i<1<<m;i++){
  let n=0;for(let x=i;x;x&=x-1)n++;
  if(n>2&&i!==special)continue;
  let mask=0n;for(let x=0;x<1<<m;x++)if((x&i)===i)mask|=1n<<BigInt(x);
  masks.push([i,mask]);
 }
 let Q=masks.find(([i])=>i===special)[1];
 const L=masks.filter(([i])=>i!==special).map(x=>x[1]),out=new Set;
 for(let t=0;t<1<<L.length;t++){
  if(t)Q^=L[31-Math.clz32(t&-t)];
  let n=0;for(let x=Q;x;x&=x-1n)n++;out.add(n);
 }
 return [...out].sort((a,b)=>a-b);
}
let checks=0;
for(let m=3;m<=5;m++)for(let d=3;d<=m;d++){
 const a=brute(m,d),b=men(m,d);if(a.join()!==b.join())throw Error([m,d,a,b]);checks++;
}
if(checks!==6||men(5,4).join()!=="2,6,8,10,12,14,16,18,20,22,24,26,30")throw Error("menu");
```
