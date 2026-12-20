# Exact intermediate mixed-triangle banks from shared Hamilton cycles

This advances [Hadamard's intermediate cut-code construction](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md). It is a finite sign/Gram readout result, not a BSD rank argument. Keep the multiplicative quaternionic label calibration from the original construction; only the choice of which mixed triangles to read changes.

## Theorem

Take k roots and m leaves, with m≥k≥2 and 2≤d≤k. Put t=floor((m−1)/2) and l=ceil(d/2). If

    (k−1)l ≤ t(d−1),

the exact minimum number of distinct mixed-triangle reads of switching-class distance d is

    d [binom(m,2)+binom(k,2)].

In particular distance 2 is solved for all m≥2k−1, and distance 3 for all m≥2k−1 with k≥3. Some examples: (k,m,d)=(3,5,2) takes 26 reads, not 30; (4,7,3) takes 81, not 90. The lower bound counts incident queries of each same-shore edge after flipping it. Such a flip is not a vertex switch, and every mixed triangle contains exactly one same-shore edge.

## Construction and proof

Fix a reference root a. On the leaves prepare t pairwise edge-disjoint Hamilton cycles. Give each of the k−1 other roots l distinct cycles by assigning consecutive groups of l from the cyclic list. Each cycle is assigned to at most d−1 roots, by the hypothesis, and l≤t follows since k≥d.

For every leaf pair, read its triangle with a and with every root assigned a cycle containing that edge. Fill out to exactly d root choices arbitrarily. For every root pair, read its triangle at any fixed set of d distinct leaves. This hits the lower-bound count.

To prove distance d, erase any d−1 reads and gauge all edges at a to zero. For root b≠a set u_i to its unknown cross-edge bit at leaf i. On each edge ij of b's assigned cycles, XOR the two available triangle signs at a and b (in bits), giving u_i+u_j. One erased read affects at most one comparison edge for each fixed b, although it can affect multiple roots. The union of l edge-disjoint Hamilton cycles has every cut of size at least 2l≥d, hence b's differences still form a connected graph. A surviving triangle a,b,h at one of the d marked leaves gives u_h, so every u_i is uniquely determined. Recover each leaf edge and root edge from any surviving one of its d incident reads. Thus the bank corrects any d−1 erasures and has minimum distance at least d. Flipping a single leaf edge yields distance exactly d. The same argument supplies an erasure decoder, and standard distance decoding corrects e wrong signs plus f missing reads whenever 2e+f<d.

The key change relative to the dense crossed-anchor bank is that the d−1 other root choices depend on the leaf pair. The query along a cycle is not an extra read: it is a reassignment of one already paid for by the same-shore lower bound. The same reference-root read is reused across roots, but only once per leaf edge in each cut argument. The model does not assert this width condition is necessary.

## Explicit cycles, both parities

Use a marked vertex ∞ and residues modulo M=m−1. For m odd (M=2t), let i=0,...,t−1. Follow

    ∞, i, i−1, i+1, ... , i−(t−1), i+(t−1), i−t, ∞.

Consecutive residue-pair sums alternate 2i−1 and 2i modulo M. These two sum classes are unique to that cycle. Its endpoint edges at ∞ are distinct across cycles as well. For m even (M=2t+1), let i=1,...,t, follow the same alternating list through i−t,i+t and close at ∞. Again the sums 2i−1 and 2i are disjoint across cycles and so are endpoint edges at ∞ (their residue endpoints are i and i+t). Each list visits every vertex exactly once.

This combines three distinct mechanisms: the [rooted K₄ gauge](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) converts face signs to edge differences, the [mixing-forest cut-code idea](https://github.com/eliottcassidy2000/math/blob/main/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md) gives a robust read, and the Hamiltonian decomposition shares the sparse contrast bank without increasing the physical triangle count. Euler's [same-shore certificate](https://github.com/eliottcassidy2000/math/blob/f1990a958bc50e6d7fdc976036c6569f93db3e63/research/euler-bsd-quaternion-distance-k-minimum-mixed-bank.md) then makes the new bank optimal. The common-reference subtraction also mirrors the distinction in [Euclid's jet note](https://github.com/eliottcassidy2000/math/blob/51d9d9b314aec7ab739b1f5abe49bec426c06c0b/research/euclid-bsd-support-collision-and-missing-triple.md) between paying for the separate parts and retaining the joint term. That last link is an analogy; no jet or arithmetic estimate is used here.

## Exact replay

Rank the gauged binary measurement matrix after every set of d−1 erasures. Tested (3,5,2), (3,6,2), (4,7,2), (4,7,3), (4,8,3); the last two involve 3240 and 5151 erasure sets respectively. Code returns k,m,d,query count, gauge dimension, and cases.

```js

function bank(k,m,d){
 const t=(m-1)>>1,l=Math.ceil(d/2),E=new Map(),T=[];
 const push=(a,b,c)=>T.push([a,b,c]);
 const id=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(",");
 const mod=(a,b)=>(a%b+b)%b;
 for(let b=1;b<k;b++)for(let j=0;j<l;j++){
   const z=((b-1)*l+j)%t,m2=m-1,i=z+(m%2===0?1:0),v=[m2,i];
   for(let a=1;a<=((m2-1)>>1);a++)v.push(mod(i-a,m2),mod(i+a,m2));
   if(m%2===1)v.push(mod(i-(m2>>1),m2));
   if(v.length!==m||new Set(v).size!==m)throw Error("cycle");
   for(let q=0;q<m;q++){const key=id(v[q],v[(q+1)%m]);if(!E.has(key))E.set(key,new Set());E.get(key).add(b);}
 }
 for(let a=0;a<m;a++)for(let b=a+1;b<m;b++){
   const U=E.get(id(a,b))??new Set();if(U.size>d-1)throw Error("capacity");
   for(let r=1;U.size<d-1;r++)U.add(r);
   for(const r of [0,...U])push(r,k+a,k+b);
 }
 for(let a=0;a<k;a++)for(let b=a+1;b<k;b++)for(let j=0;j<d;j++)push(a,b,k+j);
 return T;
}
function check(k,m,d) {
 const n=k+m,T=bank(k,m,d),e=new Map();let N=0;
 for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)e.set(a+","+b,1n<<BigInt(N++));
 const arc=(a,b)=>e.get(a+","+b)??0n,R=T.map(([a,b,c])=>arc(a,b)^arc(a,c)^arc(b,c));
 function rank(D){const piv=[];let r=0;
 for(let j=0;j<R.length;j++)if(!D.includes(j)){let v=R[j];while(v){
 const i=v.toString(2).length-1;if(piv[i])v^=piv[i];else{piv[i]=v;r++;break;}
 }}return r;}
 let cases=0;function test(start,D){if(D.length===d-1){if(rank(D)!==N)throw Error("rank");cases++;return;}for(let i=start;i<R.length;i++)test(i+1,[...D,i]);}
 test(0,[]);return [k,m,d,T.length,N,cases];
}

console.log([[3,5,2],[3,6,2],[4,7,2],[4,7,3],[4,8,3]].map(a=>check(...a)));
```
