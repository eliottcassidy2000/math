# Adaptive-length shared Collatz transport: exact 11/5 budget

**Computer-assisted theorem.** For every integer y prime to 3 there exists a reverse shortcut word having j odd blocks, 1<=j<=20, preserving a unit at its final endpoint and costing at most floor(11j/5) elementary shortcut steps. This is a finite cover of all unit residue classes modulo 3^21, certified below without allocating that modulus.

Consequently, for every h>=1 and positive endpoint bank all congruent modulo 3^(h+1) and prime to 3, there exists a shared h-odd reverse word leaving all predecessors prime to 3 and costing at most (11/5)h+26/5. The weaker requirement of congruence modulo 3^h suffices for the same bound when the final predecessor need not remain a unit. This improves Euler's fixed block 37/16 rate. The result is a uniform upper bound on transport, not a claim that 11/5 is the optimal asymptotic constant or that the inverse predecessors have contracted height.

## Exact sparse cover

Let T_j(y) be Euler's minimal reverse cost with j blocks, a unit required at the final endpoint, and address mod 3^(j+1). T_0=0 on the two units mod 3 and +infinity otherwise. Reverse block a>=1 acts by (2^a y−1)/3, legal iff 2^a y=1 mod 3. For any positive endpoint this output is positive, and all congruent endpoints lift together at the indicated precision.

Write B_j for the residual unit addresses modulo 3^(j+1) with T_i(y)>floor(11i/5) for every i in [1,j]. Start B_0={1,2} mod3. First lift B_(j-1) to its three descendants mod 3^(j+1), then retain just those which fail the new optimum. A surviving address has not yet acquired a cheap block of ANY tested length; this is different from just recording the worst T_j.

For j<=14 compute T_j on all units by Euler's cyclic minimum sweep. For j>14, each surviving address is tested by an exact bounded DFS: if budget b<j it is impossible; otherwise enumerate first legal a=1,...,b−j+1, since every remaining block needs at least one step. After the block the correct reduced residue is (2^a y mod 3^(j+1)−1)/3. Reject nonunits; evaluate at j=14 from the stored complete table. Both the residue reduction and every attempted offset are exact integers. The following are the residual counts:

    j     1  2  3  4   5    6    7     8     9    10    11     12     13     14    15    16    17    18    19  20
    |B|   2  6 16 44  89  225  575  1456  3667  4145  8064  15687  29529  53411  9365  7058  4943  2878  1386   0

In particular every all-depth prefix of the finite residue cover acquires a priced block by j=20. The long table is not a probability statement; all 2*3^20 units are accounted for by refining only unresolved residue cylinders.

## Concatenation and exact terminal handling

If remaining odd-depth r>=20 in the extra-digit (unit-preserving) case, choose a priced j<=20 according to the current address. The leftover endpoints stay congruent mod 3^(r−j+1) and all are units, so repeat until r<=19. For r<=16 Euler's exact cost maxima are [4,7,10,12,14,17,19,21,23,25,27,29,31,33,35,37]. For r=17,18,19 concatenate length 16 with 1,2,3 giving 41,44,47. For r=0 the cost is zero. The residual excess over 11r/5 is at most 26/5, attained in this upper-bound list at r=19. No accumulated excess is paid on the variable blocks.

For the exact-capacity version, run the same algorithm only while r>=21, so a chosen block consumes at most r−1 odd steps. At the endpoint r<=20, the same maxima bound the ordinary costs (one can choose an extra-digit lift of a single endpoint residue; ordinary legality needs only the original r digits). For 17..20 use a length-16 unit-preserving prefix, then the ordinary terminal block of length 1..4. This gives the same 26/5 bound. All starts stay positive. Congruence precision, not actual size ordering, is what guarantees this shared transport.

## Reproducible exact certificate (JavaScript)

```js
let old=new Uint8Array([255,0,0]),bad=[1,2],counts=[];
for(let h=1;h<=14;h++){
  const m=3**(h+1),p=2*m/3,arr=new Uint8Array(m);arr.fill(255);
  let y=1,best=Infinity;
  for(let j=2*p;j>=0;j--){
    if(j<p){let d=best-j;if(d>254)throw Error("cost");arr[y]=d;}
    if(j%2===0){let a=old[(y-1)/3];if(a!==255)best=Math.min(best,j+a);}
    y=(y+(y&1)*m)/2;
  }
  const cur=[];
  for(const i of bad)for(let k=0;k<3;k++){
    const y=i+k*m/3;if(arr[y]>Math.floor(11*h/5))cur.push(y);
  }
  bad=cur;counts.push(bad.length);old=arr;
}
const memo=new Map();
function feasible(y,h,B){
  if(B<h||y%3===0)return false;
  if(h===14)return old[y]<=B;
  const m=3**(h+1),key=h+","+y+","+B;
  if(memo.has(key))return memo.get(key);
  let next=y;
  for(let a=1;a<=B-h+1;a++){
    next=2*next%m;
    if(next%3!==1)continue;
    const z=(next-1)/3;
    if(z%3&&feasible(z,h-1,B-a)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
}
for(let h=15;h<=20;h++){
  const m=3**h,cur=[];
  for(const i of bad)for(let k=0;k<3;k++){
    const y=i+k*m;if(!feasible(y,h,Math.floor(11*h/5)))cur.push(y);
  }
  bad=cur;counts.push(bad.length);memo.clear();
}
console.log(counts);
if(counts.join()!=="2,6,16,44,89,225,575,1456,3667,4145,8064,15687,29529,53411,9365,7058,4943,2878,1386,0")throw Error("cover");
```

## Continuity across topics

- [Euler's shortest shared reverse compiler](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713) supplies T_j and the fixed block comparison; variable depths improve the worst rate without evaluating an enormous full table.
- [Kaczynski's marked five-odd join](https://github.com/eliottcassidy2000/math/commit/b73e0abc226496038f430436d7d5d5074cb5787a) separates the actual ascent/height ballot from the common suffix transport, a condition this cover does not enforce.
- [Reflected Farey prefix cross-section](https://github.com/eliottcassidy2000/math/commit/893e418291c7d165b4e278922cb541ceb4e6d47e) supplies the principle of retaining a shorter available branch and refining only the other cylinders; here the first cheap depth is a prefix cover in ternary endpoint digits.
- [Pinned-star length-limited Huffman valuation](https://github.com/eliottcassidy2000/math/commit/4f6a3d448b176e2eb7c6d45440d8cd88dc694540) makes the distinction between a word budget and uniform depth exact. The stopping wheel is not a Huffman optimizer, but it similarly charges variable lengths.
- [Gilbreath collision critical gauge stopping cover](https://github.com/eliottcassidy2000/math/commit/3975555b9a6642408a785b74aa59742d13adfbbf) replaces the fixed uniform layer by a first certified barrier. This is the finite integral counterpart, with no almost-everywhere exception: the residual set is exactly empty.

Neither this bound nor the entropy lower bound for uniformly short transport implies Collatz descent. This is a verified finite coverage result used to infer a uniform infinite-length transport bound.
