# Exact prime-prefix thresholds for individual dyadic valuation shells

The [opposite-run shell certificate](https://github.com/eliottcassidy2000/math/blob/d0dcee201eea24e42e2f4b9e37a5247174c9e865/research/gilbreath-prime2-shiu-forces-named-dyadic-shells.md) forces a driver somewhere in a band of valuations. For one **exact** valuation the criterion is sharper and has an exact converse. In the first odd-prime prefix reaching 179,735,183, every later right edge—even after arbitrary increasing odd continuations—has at least one odd half-gap driver at each v₂(j+1)=0,1,…,18. These 19 witnesses are disjoint. The new information is the valuations, not a competitive lower bound on total right-edge mass.

Number the source points starting at prime 3 by zero and let a_i=(p_i−1)/2 mod 2. If the prefix ends at index M, write P=2^k, Q=2P. Then **every** completion contains an odd driver with v₂(j+1)=k if and only if for each residue s modulo Q the known prefix contains some
`i ≡ s (mod Q), i+P ≤ M, and a_i ≠ a_(i+P)`.
In particular the first prefix with this universal property is exactly the last needed of the earliest discrepancies in the Q named classes. There is no assumption about spacing or density of the discrepancies.

**Proof and sharp absence witness.** Fix any endpoint n≥M, and put A(y)=a_(n−y) on 0≤y≤n. Let d be the source-point edge parities, so the half-gap driver at j has parity d_(j+1). Reversed Newton inversion is A(y)=⊕_(t⊆y) d_t, where subset means binary submask. For each q with Qq+P≤n, XOR A(Qq) and A(Qq+P). Every term with bit k zero cancels, and both coordinates have lower k bits zero. Thus
`A(Qq) XOR A(Qq+P) = XOR_(v⊆q) d_(Qv+P)`.
The high-index transform is triangular with diagonal one, so the entire exact-valuation shell vanishes iff every one of these source pairs agrees. In ordinary order the starting indices of the pairs are i=n−Qq−P, exactly the allowed i≡n−P mod Q. If this phase has a known mismatch, no extension can avoid the shell. Conversely if it has no known mismatch, choose an arbitrarily late final n in that phase. The required pairs are disjoint, so fill all unknown parities by matching their partners (unpaired positions are free). Realize any such parity extension by using a positive even gap of 2 for a bit flip and 4 for no flip. This yields a genuine increasing odd-integer continuation with the shell completely absent.

**Simultaneous absence also has an exact test.** To zero a set of valuation shells, draw all the corresponding equality edges in reversed addresses: y→y−2^v₂(y) whenever that valuation is selected. It is a subforest of the tree that removes the least set bit at each step. A compatible completion exists exactly when no connected component contains two known opposite bits. Thus separately possible omissions need not be jointly possible; chaining equality edges before forgetting the unknown labels is essential.

## Earliest genuine-prime cutoffs

| k | first endpoint forcing the shell | last discrepancy start mod 2^(k+1) |
|---:|---:|---:|
| 0 | 7 | 1 |
| 1 | 19 | 0 |
| 2 | 167 | 1 |
| 3 | 617 | 7 |
| 4 | 857 | 2 |
| 5 | 2,843 | 59 |
| 6 | 10,459 | 62 |
| 7 | 13,907 | 234 |
| 8 | 50,591 | 323 |
| 9 | 115,783 | 187 |
| 10 | 283,817 | 1188 |
| 11 | 569,461 | 3766 |
| 12 | 1,551,551 | 7172 |
| 13 | 3,126,661 | 4093 |
| 14 | 9,104,357 | 2750 |
| 15 | 19,276,111 | 15036 |
| 16 | 35,116,391 | 121824 |
| 17 | 94,225,073 | 73476 |
| 18 | 179,735,183 | 317065 |

Through 400,000,000 there are still two missing start-residue classes for k=19 and 2,832 for k=20. By the converse these are actual obstructions to a **universal synthetic-continuation** claim at that prefix length, not evidence of a failure on later actual prime edges. The argument neither bounds the actual next gap nor proves Gilbreath's conjecture.

## Exact replay

```js
function census(limit,maxK){
 const C=new Uint8Array((limit>>4)+1), A=new Uint8Array(Math.ceil(limit/(Math.log(limit)-2)));
 const get=x=>C[x>>4]>>(x>>1&7)&1;
 for(let p=3;p*p<=limit;p+=2)if(!get(p))for(let j=p*p;j<=limit;j+=2*p)C[j>>4]|=1<<(j>>1&7);
 let N=0;for(let p=3;p<=limit;p+=2)if(!get(p))A[N++]=(p>>1)&1;
 if(N>A.length)throw Error("capacity");
 const R=[];
 for(let k=0;k<=maxK;k++){
  const P=2**k,Q=2*P,S=new Uint8Array(Q);let left=Q,last=-1,s=-1;
  for(let i=0;i+P<N&&left;i++)if(!S[i&(Q-1)]&&A[i]!==A[i+P]){s=i&(Q-1);S[s]=1;last=i+P;left--}
  R.push([k,left,last,null,s]);
 }
 const M=new Map(R.map(row=>[row[2],[]]));
 for(const r of R)M.get(r[2]).push(r);
 let i=0, lastOrd=Math.max(...M.keys());
 for(let p=3;p<=limit&&i<=lastOrd;p+=2)if(!get(p)){for(const r of M.get(i)??[])r[3]=p;i++}
 return {N,R};
}
const assert=require('node:assert/strict');
const x=census(400000000,20);
assert.equal(x.N,21336325);
assert.deepEqual(x.R,[[0,0,2,7,1],[1,0,6,19,0],[2,0,37,167,1],[3,0,111,617,7],[4,0,146,857,2],[5,0,411,2843,59],[6,0,1278,10459,62],[7,0,1642,13907,234],[8,0,5187,50591,323],[9,0,10939,115783,187],[10,0,24740,283817,1188],[11,0,46774,569461,3766],[12,0,117764,1551551,7172],[13,0,225277,3126661,4093],[14,0,608958,9104357,2750],[15,0,1227452,19276111,15036],[16,0,2153440,35116391,121824],[17,0,5447428,94225073,73476],[18,0,10016393,179735183,317065],[19,2,20509280,383630981,62048],[20,2832,21335951,399992639,1413007]]);
```
