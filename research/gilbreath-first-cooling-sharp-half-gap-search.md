# Sharp half-gap search scale for first-cooling profiles

Let x[0:n] be an arbitrary nonnegative integer right edge, ordered from the newest gap toward the apex. Put y[0]=h and y[j+1]=|y[j]-x[j]|, for nonnegative integer h. Define F_x(h) as the first index j for which x[j]>=2 and y[j+1]<=1, or infinity. Write S_j=sum_{i<=j} x[i] and S_{-1}=0.

## Previously established right-endpoint rule

Use the [right-edge tomography lemma](https://github.com/eliottcassidy2000/math/blob/f9b6d97c34c6ba2027c9233e1ec2628fb0086367/research/gilbreath-first-cooling-right-edge-tomography.md). For completeness, its all-parity version gives the search upper bound directly.

For each hot position j the fiber {h:F_x(h)=j} is nonempty and has maximum **S_j+1**. Indeed, at h=S_j+1 the complete prefix is on the subtraction branch, and all earlier outgoing values are at least x[j]+1>=3. The outgoing value at j is 1. If h>S_j+1 the same subtraction branch gives an outgoing value >1 at j. Cold positions never occur in the profile.

Thus the profile recovers the hot mask and the marked prefix sums at its hot sites. With the full coordinatewise parity tape it recovers the entire old front: at each cold site the parity bit is the integer there, and each hot height is the difference of two successive marked prefix sums minus the cold heights between them. This works also with no hot sites, and after the last hot site. In particular, two different old fronts with the same parity tape must differ in first cooling for some appended h. A witness is the larger right endpoint of any unequal marked fiber (treat the empty fiber as having no endpoint). There need not be such an h available as the actual next prime gap.

## Exact bounded-height compilation

Take H=max(1,max(x)). For each suffix starting at j, and each input v in [0,H], tabulate its first cooling by a backwards sweep over j. The update reads its immediate test or the successor entry at |v-x[j]|; [0,H] is invariant. For h>H, arithmetic is pure subtraction until the first j with S_j>=h-H. This j cannot cool yet at an earlier site; the outgoing value at j is h-S_j in [1,H]. Check the hot test at j, then use the suffix table at j+1. If no such j exists, nothing cools.

The entries h in [0,H] come directly from the table. Every remaining h with a nontrivial answer is in a band H+S_{j-1}<h<=H+S_j, and all h>H+S_{n-1} have response infinity. With a linear sweep over the bands this gives an exact full-profile compiler in O(nH) time; two rolling suffix rows and the output suffice. Two capped fronts can therefore be compared for all appended half-gaps, not just the next one.

## Sharp linear search coefficient at fixed cap

For length n, cap H and a common parity tape, every unequal pair separates by h<=Hn+1: use the larger endpoint of an unequal labeled fiber. For every fixed H>=7 this coefficient H is optimal, even with a fixed histogram, common coordinatewise residues modulo 2, common hot mask, same maximum and same apex.

Let A=(7,2,2,2,6,1), B=(7,6,2,2,2,1). Their responses already differ at input 2. Add the common guard G consisting of H-4 copies of 1 followed by (2,2). A run of r ones maps any input h<=r to {0,1}, and otherwise subtracts r. The two 2s cool for every incoming value in [0,5]. Consequently G guarantees a common cooling site at all inputs <=H+1. At input H+2 the ones leave 6 and the 2s leave 2, with no cooling, so A and B differ there.

Now prefix k copies of H to both guarded fronts. Whenever h<=kH+H+1 either a common hot site cools in the prefix, or the value after the prefix is <=H+1: until entry into [0,H+1] the steps only subtract H, and that interval is invariant. At h=kH+H+2 all k steps subtract without cooling and leave H+2. Thus the **least separating input is exactly (k+1)H+2**. The length is n=k+H+4 and the least input is Hn-H(H+3)+2. This matches the universal bound up to an additive constant at fixed cap. Both fronts are positive and hence realizable as positive integer half-gap tapes by [inverse folding](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md), not necessarily on prime gaps.

## Actual-prime checks

Using [the 2339 omission fronts](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md), the full set of separating nonnegative hypothetical half-gaps is
`0,1,5,6,8,9,13,14,16,17,18,19,20,21,22,23,24,25,26`.
Only h=1 here is asserted to be the actual next half-gap; this separation set also appears in [the independent replay](https://github.com/eliottcassidy2000/math/blob/a4395a2627ff18978338adbbcee60df5fee28958/research/fermat-gilbreath-first-cooling-right-endpoint-inverse.md).

The [unomitted local fronts ending 81,727 and 399,667](https://github.com/eliottcassidy2000/math/blob/2442103b9cfc03285d99d745de1b37faa0f72368/research/littlewood-gilbreath-untouched-window-cooling-alias.md) have exactly 20 separating inputs: 0,4,5,6,8,12,14,15,16,20,21,22,24,25,26,27,28,29,30,31. The real next half-gap is 5. For the deeper pair ending 13,709 and 1,602,749 there are exactly 14, with least input 1 (the real one). These are two local consecutive-prime comparisons, not tests on the untouched prime-2 wall.

The archive's [staircase address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) keeps coordinates and sibling heights separate. Here the right endpoints of the first-hit fibers recover the missing cumulative height; parity fixes the unmarked increments, not the hot increments by itself. The [balanced bond charge prefix-sum argument](https://github.com/eliottcassidy2000/math/blob/7b5b3d0c3ffa482a3757add883de43d226f401d9/research/graphic-charge-bipartite-odd-prime-scalar-and-plateau.md) uses marked prefix sums for a different purpose (distinct forbidden residues). The common move is preserving ordered prefix information; the bond sums live in a finite group, the cooling endpoints in the ordered integers.

## Exact replay

```js
const P=[];
for(let n=3;n<=2339;n+=2){
 let ok=true;for(let d=3;d*d<=n;d+=2)if(n%d===0){ok=false;break}
 if(ok)P.push(n)
}
const front=del=>{let x=[],p;for(const q of P)if(!del.includes(q)){
 if(p){let h=(q-p)/2;const a=[h];for(const z of x)a.push(h=Math.abs(h-z));x=a}p=q
}return x};
function compile(x){
 const H=Math.max(1,...x),S=x.reduce((s,v)=>s+v,0),out=Array(H+S+1).fill(-1);
 let row=Array(H+1).fill(-1),s=S;
 for(let j=x.length-1;j>=0;j--){
   s-=x[j];
   const hit=v=>x[j]>=2&&v<=1?j:row[v];
   for(let v=H+1-x[j];v<=H;v++)out[s+x[j]+v]=hit(v);
   row=Array.from({length:H+1},(_,v)=>hit(Math.abs(v-x[j])));
 }
 for(let v=0;v<=H;v++)out[v]=row[v];
 return out
}
const first=(x,h)=>{for(let j=0;j<x.length;j++){
 h=Math.abs(h-x[j]);if(x[j]>=2&&h<=1)return j;
}return -1};
const a=front([2293,2297]),b=front([2297,2309]),A=compile(a),B=compile(b);
const gaps=Array.from({length:Math.max(A.length,B.length)},(_,h)=>h).filter(h=>{
 const u=A[h]??-1,v=B[h]??-1;
 if(u!==first(a,h)||v!==first(b,h))throw Error('compiler');
 return u!==v
});
if(gaps.join()!=='0,1,5,6,8,9,13,14,16,17,18,19,20,21,22,23,24,25,26')throw Error('omission');
for(let H=7;H<=30;H++)for(let k=0;k<=40;k++){
 const p=[...Array(k).fill(H),...Array(H-4).fill(1),2,2];
 const u=compile([...p,7,2,2,2,6,1]),v=compile([...p,7,6,2,2,2,1]);
 if(u.findIndex((x,h)=>x!==v[h])!==(k+1)*H+2)throw Error('sharp cutoff');
}
const E=compile([10,8,7,3,2,1,1,1,1,0,0,0,1]),F=compile([10,8,3,3,4,1,1,1,1,0,0,0,1]);
const D=(x,y)=>Array.from({length:Math.max(x.length,y.length)},(_,h)=>h).filter(h=>(x[h]??-1)!==(y[h]??-1));
if(D(E,F).join()!=='0,4,5,6,8,12,14,15,16,20,21,22,24,25,26,27,28,29,30,31')throw Error('prime pair');
const G=compile([6,4,3,3,3,2,1,0,0,1,1,1,1,0,0,1,1,1,1,0,1]);
const I=compile([6,2,5,5,3,2,1,0,0,1,1,1,1,0,0,1,1,1,1,0,1]);
if(D(G,I).join()!=='1,2,4,8,10,11,15,16,18,19,21,22,23,24')throw Error('deeper pair');
```
