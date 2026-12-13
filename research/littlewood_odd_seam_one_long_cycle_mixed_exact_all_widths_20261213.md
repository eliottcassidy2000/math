# Exact odd-seam layers with one long cycle and any number of transpositions

For n=2k+1, delete the identity seam and a permutation seam π from the complete named comparison block. Suppose π has at most one cycle of length ≥3, with any number of transpositions and fixed points. Then **at every width**, the minimum number of path layers is k if π moves at least k names, and k+1 otherwise. This supplies an elementary, explicit certificate in the mixed tight-budget cases, complementing the [large-width Hamilton decomposition theorem](https://github.com/eliottcassidy2000/math/blob/57789216dc92f92e0e77fa4a4bacb9b0d11913948/research/erdos_odd_registered_seams_large_width_apex_hamilton_reduction_20261213.md). It does not settle arbitrary mixed cycle types at every finite width.

The path-layer lower bound and the k+1 upper bound are as in the [zigzag proof](https://github.com/eliottcassidy2000/math/commit/3e53d2a6b8a08939729de9c34d5d3c7f5505be66). That proof also covers involutions and, with one long cycle, every case of strictly more than k moved names. It remains to label a permutation moving exactly k names with one long cycle of size r and t transpositions, so k=r+2t.

## Pair signed shifts, not the standard adjacent unsigned shifts

Write the nonzero residues modulo n as ±1,…,±k. Two shifts whose difference is 1 or 2 make a Hamilton cycle in the crown graph: the two perfect matchings alternate and the two-step motion on one side is a unit translation. We will partition all shifts into pairs and cut every resulting Hamilton cycle at a different omitted comparison of π. This is the [cyclic layer method](https://github.com/eliottcassidy2000/math/blob/7c4eb8bea7da84e0e77fa4a4bacb9b0d11913948/research/gauss_odd_registered_seams_rainbow_crown_and_unit_pairing_20261213.md), but use one wrap-around pair of distance 2 when k is odd. The fixed unsigned adjacent pairing has a sum obstruction when the budget is tight and k is odd.

### One even long cycle: r=2h

Pair (1,2),(3,4),…,(k−1,k) and their negatives. To build the long cycle, start a path at x_0=1 and successively take the h−1 alternating increments
```
+(2h−1), −(2h−3), +(2h−5), …, of final magnitude 3.
```
Follow this path forward, then follow its translate by −1 in reverse, and close. The two connecting arcs have differences −1 and +1. The path's even-indexed labels are 1+2j (low odd labels); the odd-indexed labels are 2h−2j (high even labels). There is a gap of at least three between the low and the high groups, so translating by −1 produces no collision with the original path. Thus the cycle uses 2h distinct labels in [0,2h], with shifts exactly ±1,±3,…,±(2h−1). Translate its addresses by −h. For the i-th transposition, i=1,…,t, use addresses −(h+i) and h+i. These lie outside the core interval and use shifts ±(2h+2i). Each paired shift class is hit exactly once.

### One odd long cycle: r=2h+1

Pair −1 with +1, and independently pair (2,3),(4,5),…,(k−1,k) and their negatives. Take a path x_0,…,x_h with alternating increments of magnitudes 2h,2h−2,…,2, starting positive. Use x_0=1 and δ=−1 if h is odd, or x_0=0 and δ=+1 if h is even. Form the cycle
```
x_0,…,x_h, x_(h−1)+δ,…,x_0+δ, then back to x_0.
```
The original path labels are distinct, with x_(2j)=x_0+2j and x_(2j+1)=x_0+2h−2j in the separated low and high ranges. Its shifted labels are of the opposite parity. All lie in [0,2h+1]. The shifts are ±2,±4,…,±2h except that one of the signed 2s is replaced by a signed 3 of the same sign; the closing shift is −δ=±1. Indeed the changed backward edge is the negative of the final increment, plus δ of the same sign as that negative increment. Thus the long cycle hits exactly the intended signed classes, including the pair {−1,+1}.

Translate the core interval to [−h,h+1]. Give the i-th transposition the addresses −h−i and h+1+i, with shifts ±(2h+1+2i), one in each remaining signed class. Again the vertex labels do not collide. All addresses fit in [−k,k], and assigning the unused ones to fixed names completes the registration. Every chosen cycle gets one cut and leaves one spanning path at tight budget.

## Exact replay of the constructions

```js
function core(r){
 const h=r>>1,x=[r%2?(h%2?1:0):1];
 const nSteps=r%2?h:h-1;
 for(let j=0;j<nSteps;j++)x.push(x.at(-1)+(j%2?-1:1)*(r-1-2*j));
 if(r%2){
   const delta=h%2?-1:1;
   return [...x,...x.slice(0,-1).reverse().map(z=>z+delta)].map(z=>z-h);
 }
 return [...x,...x.slice().reverse().map(z=>z-1)].map(z=>z-h);
}
for(let r=3;r<=100;r++)for(let t=0;t<=100;t++){
 const k=r+2*t,n=2*k+1,C=[core(r)];
 for(let i=1;i<=t;i++)C.push(r%2?[-(r>>1)-i,(r>>1)+1+i]:[-(r>>1)-i,(r>>1)+i]);
 if(C[0].length!==r||new Set(C.flat()).size!==k||C.flat().some(z=>Math.abs(z)>k))
   throw Error("bad core labels");
 const P=[];
 if(k%2)P.push([-1,1]);
 for(let i=k%2?2:1;i<k;i+=2)P.push([i,i+1],[-i,-i-1]);
 const cls=new Map(P.flatMap((pair,i)=>pair.map(z=>[z,i])));
 const seen=new Set();
 for(const L of C)L.forEach((z,i)=>{
   const d=((L[(i+1)%L.length]-z+k)%n+n)%n-k,c=cls.get(d);
   if(c===undefined||seen.has(c))throw Error([r,t,d,c]);
   seen.add(c);
 });
 if(P.length!==k||seen.size!==k)throw Error("missing color");
}
```
