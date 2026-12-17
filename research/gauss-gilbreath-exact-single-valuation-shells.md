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

### Segmented extension and raw audit

The segmented extension closes **k=19 at prime 426,838,829**, index 22,689,022. Its final mismatch starts in residue 144,638 mod 1,048,576. Through 850,000,000, k=20 still lacks start phases 826,608 and 987,043 mod 2,097,152; the exact converse continues to apply. Hence the first 20 distinct valuation shells are forced permanently by the indicated prefix through 426,838,829.

To certify one shell from a subset of clean **raw source-bit reads** before the endpoint phase is known, split the source indices into P paths modulo P. Each path has two alternating types of edges, according to its residues modulo 2P. One discrepant recorded pair of each type is necessary and sufficient; necessity follows by completing the unrecorded sites for the missing phase. The two pairs can share a site precisely when the path contains a three-term alternating word with spacing P. Thus its optimal cost is three reads if such a triple exists and four otherwise. The total sharp cost is 4P minus the number of paths with an alternating triple. Examples at the *earliest* forcing prefixes: shell 10 costs 3,083 reads, shell 15 costs 98,312, and shell 18 costs 786,536. A phase-aware adaptive clean audit needs only the two locations of its own discrepancy. This is a raw-read result, not a lower bound on pooled XOR counts.

More generally, to distinguish the fixed genuine prefix from any zero-shell alternative under e wrong bits and h flagged erasures, replace one edge of each type by d=2e+h+1 edges of each type. For any given phase its equality pairs are disjoint, so distance to that phase's zero-shell alternatives is the number of fully read mismatches. An optimum per path chooses exactly d discrepant edges of each type, minimizing the number of connected components in their union; the resulting read count is 2d plus that minimum. A left-to-right path DP tracks the two selected edge counts and whether the previous edge was selected, in O(path length·d²) time. This argument is for fixed banks of distinct source addresses.

```js
function extra(limit,ks){
 let root=Math.floor(Math.sqrt(limit)),small=new Uint8Array(root+1),pp=[];
 for(let p=3;p<=root;p+=2)if(!small[p]){pp.push(p);for(let j=p*p;j<=root;j+=2*p)small[j]=1;}
 const Qmax=2**(Math.max(...ks)+1),A=new Uint8Array(Qmax),mask=Qmax-1;
 const P=ks.map(k=>2**k),left=P.map(x=>2*x), S=P.map(x=>new Uint8Array(2*x));
 const out=ks.map(k=>[k,0,0,0]);let t=0;
 const B=1<<21;
 for(let lo=3;lo<=limit;lo+=2*B){
  const end=Math.min(lo+2*B-2,limit),M=new Uint8Array(B);
  for(const p of pp){let j=Math.max(p*p,Math.ceil(lo/p)*p);if(j%2===0)j+=p;for(;j<=end;j+=2*p)M[(j-lo)>>1]=1;}
  for(let n=lo;n<=end;n+=2)if(!M[(n-lo)>>1]){
   const b=(n>>1)&1;
   for(let z=0;z<ks.length;z++)if(left[z]&&t>=P[z]){
    let i=t-P[z],s=i&(2*P[z]-1);
    if(!S[z][s]&&b!==A[i&mask]){S[z][s]=1;left[z]--;out[z]=[ks[z],left[z],t,n,s];}
   }
   A[t++&mask]=b;
  }
  if(!left.some(Boolean))break;
 }
 return {t,out,left,residual:S.map((a,i)=>left[i]>20?[]:Array.from(a.entries()).filter(x=>!x[1]).map(x=>x[0]))};
}
const assert=require('node:assert/strict');
assert.deepEqual(extra(850000000,[19,20]),{"t":43581965,"out":[[19,0,22689022,426838829,144638],[20,2,39616904,768692237,819592]],"left":[0,2],"residual":[[],[826608,987043]]});
```

For the clean read counts, use the following replay:
```js
function readCensus(limit,rows){
 const C=new Uint8Array((limit>>4)+1), A=new Uint8Array(Math.ceil(limit/(Math.log(limit)-2)));
 const get=x=>C[x>>4]>>(x>>1&7)&1;
 for(let p=3;p*p<=limit;p+=2)if(!get(p))for(let j=p*p;j<=limit;j+=2*p)C[j>>4]|=1<<(j>>1&7);
 let N=0;for(let p=3;p<=limit;p+=2)if(!get(p))A[N++]=(p>>1)&1;
 if(N>A.length)throw Error("capacity");

 return rows.map(([k,M])=>{
 const P=2**k,Q=2*P,T=new Uint8Array(P);
 for(let i=0;i+Q<=M;i++)if(A[i]===A[i+Q]&&A[i]!==A[i+P])T[i&(P-1)]=1;
 const shared=T.reduce((a,b)=>a+b,0);
 return [k,M,shared,4*P-shared];
 });
}
const assert=require('node:assert/strict');
assert.deepEqual(readCensus(179735183,[[0,2],[1,6],[2,37],[3,111],[4,146],[5,411],[6,1278],[7,1642],[8,5187],[9,10939],[10,24740],[11,46774],[12,117764],[13,225277],[14,608958],[15,1227452],[16,2153440],[17,5447428],[18,10016393]]),[[0,2,1,3],[1,6,2,6],[2,37,4,12],[3,111,8,24],[4,146,15,49],[5,411,28,100],[6,1278,62,194],[7,1642,112,400],[8,5187,250,774],[9,10939,498,1550],[10,24740,1013,3083],[11,46774,2029,6163],[12,117764,4082,12302],[13,225277,8160,24608],[14,608958,16373,49163],[15,1227452,32760,98312],[16,2153440,65444,196700],[17,5447428,131044,393244],[18,10016393,262040,786536]]);
```
