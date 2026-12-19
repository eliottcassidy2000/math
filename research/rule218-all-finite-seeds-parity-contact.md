# Rule 218 separates from Rule 90 on every finite mixed-parity seed

[The two-seed first-contact theorem](https://github.com/eliottcassidy2000/math/blob/e8b01350ad0cbb2967a9e8ba472d0d2b1d6f1e48/research/rule218-first-three-contact-two-seed-exact.md) also identifies a special class with odd populations in both lanes. Here is the classification for **all** finite seeds, including seeds where both lanes have even population. The two rules agree forever exactly when the whole support lies on one parity, including empty support. A mixed seed gets an explicit linear-time-in-width upper bound on the first differing row (not on the work needed to simulate it).

## Transport through a shared dyadic reset

Translate the finite seed into nonnegative coordinates. Let P(z) and Q(z) be its two parity-lane polynomials over F₂, with lane j denoting physical positions 2j,2j+1. The spatial coordinate translated by t evolves under Rule 90 by the multiplier 1+z on both lanes: translation by t changes X+X⁻¹ into 1+X² per step. If one lane is zero, each row stays on one parity and never contains 111. Since Rule 218 is Rule 90 XOR the local 111 indicator, the two orbits then coincide.

Suppose both lane polynomials are nonzero. Denote their vanishing orders at z=1 by a and b and exchange names, but not their physical parities, so that a≥b. Put v=a, h=a−b+1, D=max(deg P,deg Q) and let B be the least dyadic integer at least h. Choose any dyadic N≥max(v+1,D−v+B+2). At time t=N−1−v the lane polynomials, below coefficient N, agree with the formal power series

    P(z)/(1+z)^(v+1),    Q(z)/(1+z)^(v+1).

Indeed (1+z)^N=1+z^N, so going backward by v+1 at that reset introduces no error below N.

The first series is P₀/(1+z), with P₀(1)=1 and deg P₀≤D−v, so every coefficient from D−v onward is one. The second is Q₀/(1+z)^h, with Q₀(1)=1. Rewrite it as U/(1+z^B), with U=Q₀(1+z)^(B−h), degree at most D−v+B−1. From index D−v onward its coefficients are B-periodic: adding B introduces only the corresponding coefficient of U above its degree. This periodic tail is nonzero, because if the series were a polynomial then (1+z)^h would divide Q₀. Thus a one occurs in every B consecutive indices of that tail.

Use one of those ones at a lane index j between D−v+1 and D−v+B, inclusive. Both potential flanking indices j−1 and j+1 in the other lane are in its all-one region and below N. The physical parity specifies which two consecutive lane indices to use; together with the marked one these give 111. If Rules 90 and 218 have not already diverged, they must differ one step later, no later than row N−v. The proof also gives infinitely many marked Rule 90 witness rows by increasing the power of two N; it says nothing about the subsequent Rule 218 orbit after first disagreement.

The carrier is genuinely different from a population-parity test. If both lane populations are even, the simple row N−1 can have no interior ones in either lane; changing to N−1−v restores a solid lane and a nonzero periodic lane together. In the stationary singleton prize comparison the other parity lane is empty in Rule 90; this theorem does not transfer to Rule 30 or to integer Gilbreath.

## Replay

All 8,128 mixed-parity seeds with leftmost 1 fixed at position 0 and support in 14 slots are checked, including 2,016 with even populations in both lanes. The code tests the specific witness time, not just existence before the bound.

```js
const deg=x=>x.toString(2).length-1;
function val(x){
 let v=0;
 for(;;){
  let y=x, q=0n;while(y>1n){const h=1n<<BigInt(deg(y)-1);q^=h;y^=h^(h<<1n);}
  if(y!==0n)return v;x=q;v++;
 }
}
const rule90=x=>(x<<1n)^(x>>1n);
const hit=x=>x&(x<<1n)&(x>>1n);
const rule218=x=>rule90(x)^hit(x);
let count=0, doubleEven=0;
for(let seed=1;seed<1<<14;seed+=2){
 let P=0n,Q=0n;
 for(let j=0;j<7;j++){
  P|=BigInt((seed>>(2*j))&1)<<BigInt(j);
  Q|=BigInt((seed>>(2*j+1))&1)<<BigInt(j);
 }
 if(!Q)continue;
 const a=val(P),b=val(Q),v=Math.max(a,b),h=1+Math.abs(a-b),D=Math.max(deg(P),deg(Q));
 let B=1,N=1;while(B<h)B*=2;
 while(N<Math.max(v+1,D-v+B+2))N*=2;
 const t=N-1-v;
 let row=BigInt(seed)<<128n,c=row,first=0;
 for(let s=0;s<=t;s++){
  if(!first&&hit(row))first=s+1;
  if(!first&&row!==c)throw Error(["early diff",seed,s]);
  row=rule90(row);c=rule218(c);
 }
 if(!first||t+1<first)throw Error(["bound",seed,t]);
 let witness=BigInt(seed)<<128n;
 for(let s=0;s<t;s++)witness=rule90(witness);
 if(!hit(witness)||rule90(witness)===rule218(witness))throw Error(["witness",seed,t]);
 count++;if(a>0&&b>0)doubleEven++;
}
console.log(count,doubleEven);
```
