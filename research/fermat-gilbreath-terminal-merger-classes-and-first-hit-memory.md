# Exact terminal merger classes and lost first-hit histories on the anchored prime tape

2026-12-19. **Finite theorem plus general synchronization criterion.** This extends the [million-scale deletion cone certificate](https://github.com/eliottcassidy2000/math/commit/50eb29519d1b59d6b45d306bda5289ad1f72a6d3) and the [thirteen-way integer merger](https://github.com/eliottcassidy2000/math/commit/79da3bd8a09cce741c98ee896f6488799837a5c7). It addresses the overlap question by distinguishing agreement of two parents, agreement of a whole edge, and agreement of first-hot histories. Gauss's [parity synchronizer](https://github.com/eliottcassidy2000/math/commit/6d1baa79c535bc52dc38b575dae0c6f426b7dbc1) allows chosen gaps; below the common continuation is the **actual consecutive prime suffix**.

## 1. Finite terminal equivalence theorem

For any two finite odd-prime subsequences of equal length and common final prime, the parity of their whole right edge is identical iff their retained ordered mod-4 residue words are identical. Indeed the newest-to-oldest half-gap bit vector maps bijectively to the edge via the triangular Pascal transform mod2, and the final residue plus half-gap parities reconstructs the retained residues. If they differ, every common continuation preserves the difference, since subtracting adjacent bits recovers the preceding edge parity.

Suppose in addition both edited half-gap arrays are wholly binary at depth D, and their two tapes share the last D actual half-gaps. Then their **entire** right edges are equal in the integers. At depths d<D the rightmost value depends only on the common suffix of d+1 gaps, so is exactly equal. At every depth d>=D both values are binary and their parity agrees, so is exactly equal there too. This is a one-line conditional merger theorem for any number of edits; it requires neither a freely selected merging input nor checking midpoints separately in each cell. A common D may be replaced by the larger of the two actual cooling depths.

For single omissions at two different positions, the retained residue words agree exactly when the omitted primes are in the same maximal monochromatic run of residues modulo 4. The earlier million-scale theorem certifies every single omission binary by D=114. Therefore, at endpoint 999,983, **the 78,381 eligible omission locations** from 5 through 998,329 (leaving 114 common half-gaps after each omitted position) fall into exactly **45,083 distinct complete integer right-edge states**, with the following class-size histogram:

```
size:  1     2     3    4    5    6   7   8  9  10 11 13
count: 24948 12001 4922 2055 738  267 101 27 14 8  1  1
```

The unique size-13 class is the already verified run 241,603 through 241,771, all 3 mod4. Thus the thirteen-way merger is not just a large example: it has maximum multiplicity in this entire *eligible* terminal bank. The final 114 possible deletions are excluded from this equivalence count since their common suffix may be too short. No assertion about all future actual primes follows.

Of the four early hot exceptions in the earlier census, 5 lies in a singleton class, 7 and 11 share one full integer terminal class but have different hot depths, and 23 shares a terminal class with the completely cold omission of 19. Hence **even the entire current integer edge and all of its subsequent common appends cannot certify whether any past prime-2 wall cell was hot**. History is an independent mark, not a function of the state.

## 2. Smallest history aliases

We enumerate deletion sets of fixed size k, retaining 3 and the endpoint. First hot is the least depth d>=0 at which the half-gap apex exceeds 1, or -1 for none; add 2 to get the actual prime-2 wall row. On each endpoint compare full integer edges, not just the apex.

- k=1: first full merger of different first hits at 17, omit 7 or 11 (hot depths 1 and 2). First **cold versus hot** merger at 41, omit 19 or 23 respectively; prior edge at 37 is (3,2,0,2,1,1,0,0,0) vs (3,2,2,2,1,1,2,2,0), then the common half-gap 2 gives (2,1,1,1,1,0,1,1,1,1). Cold/hot histories are respectively 1011110001 and 1011112201.
- k=2, requiring the two deletion sets share a prime: first distinct complete apex histories with the same full edge at 23 (omit {7,13} or {7,17}, both hot). First cold/hot example at 41, omit **{13,19} or {17,19}**. They have identical integer parents in every subsequent append. At 37 their edges differ only by swapping 2 and 0 at depths 3 and 4; the incoming height is 1 at both disagreements under the actual half-gap 2. At 41 the whole edge is (2,1,1,1,1,1,0,0,1). Their apex histories are 101100111 and 101120111. The second has first hot depth4; the first never heated.

This complements [Weil's two-parent alias before merger](https://github.com/eliottcassidy2000/math/commit/eec05ccae72011758c5d9f44e4b5675c099face4) and [Hilbert's adjacent-pair omissions](https://github.com/eliottcassidy2000/math/commit/6dc70ff428bb0884947fa98db645bfd57e95d88d). Here the overlap is one deleted prime shared by two different two-omission histories; the remaining deletions are not required adjacent.

## 3. Historical information has a sharp finite cost even with the full terminal edge

Exhaust all fixed deletion counts 1–4 and endpoints through 97. The maximum number of distinct first-hit labels behind one complete edge is respectively 2,3,4,9, first attained at endpoints 17,71,41,71. For fibers containing a cold label, first appearances of at least 2,3,4,5,9 labels in the four-deletion bank occur at 37,41,43,47,71, respectively (the 9-label jump is from smaller class sizes, not a continuum claim).

At 71, the common edge
```
2,1,1,1,1,0,1,1,1,1,1,0,1,0
```
has exactly **19** four-deletion histories, 14 distinct complete apex-height histories, and first-hit labels none,0,1,2,3,4,5,6,7. The nine representative sets are:
```
none: 13,19,31,41
0: 5,7,11,13
1: 7,11,13,17
2: 11,13,17,19
3: 13,17,19,23
4: 13,19,23,29
5: 13,19,29,31
6: 13,19,31,37
7: 13,23,31,41
```
Exactly 3 are cold; counts for depths 0 through7 are 2,3,2,1,4,1,1,2. Hot-duration ranges from zero to twelve cells. A decoder recovering the historical first-hit label from the complete edge plus a single extra side register needs at least four bits on this fiber, since 2³<9. Four bits suffice for the complete fixed-count census through97 (encode the label within its terminal fiber); this does not mean four *physical* cell reads suffice, and no bounded memory claim is made for unbounded endpoints.

## Replay

```js
function Pto(X){const s=new Uint8Array((X>>1)+1),P=[];for(let p=3;p*p<=X;p+=2)if(!s[p>>1])for(let j=p*p;j<=X;j+=2*p)s[j>>1]=1;for(let p=3;p<=X;p+=2)if(!s[p>>1])P.push(p);return P}
function E(w){let B=[],h=[];for(let i=1;i<w.length;i++){let C=[(w[i]-w[i-1])/2];for(let b of B)C.push(Math.abs(C.at(-1)-b));B=C;h.push(B.at(-1))}return{B,h,hot:h.findIndex(x=>x>1)}}
function combinations(j,k,fn,a=[],i=1){if(a.length===k){fn(a);return}for(let t=i;t<j;t++)combinations(j,k,fn,[...a,t],t+1)}
const P=Pto(97);let summary=[];
for(let k=1;k<=4;k++){let max=0,end=null,firstColdHot=null,firstDistinctOverlap=null,firstColdHotOverlap=null;
for(let j=k+1;j<P.length;j++){const G=new Map();
 combinations(j,k,a=>{let ds=new Set(a),v=E(P.slice(0,j+1).filter((_,i)=>!ds.has(i)));v.a=a;
  let z=v.B.join(),L=G.get(z)||[];for(let q of L){if(k===1||q.a.some(i=>ds.has(i))){if(q.h.join()!==v.h.join()&&!firstDistinctOverlap)firstDistinctOverlap=P[j];if((q.hot<0)!==(v.hot<0)&&!firstColdHotOverlap)firstColdHotOverlap=P[j]}}L.push(v);G.set(z,L);
 });
 for(let L of G.values()){let S=new Set(L.map(v=>v.hot));if(S.size>max){max=S.size;end=P[j]}if(S.has(-1)&&S.size>1&&!firstColdHot)firstColdHot=P[j];}
}
summary.push({k,max,end,firstColdHot,firstDistinctOverlap,firstColdHotOverlap});}
console.log(summary);
const A=Pto(1000000),eligible=A.length-114-2,hist={},runs=[];let a=1;
for(let i=2;i<=eligible+1;i++)if(i===eligible+1||A[i]%4!==A[a]%4){let len=i-a;hist[len]=(hist[len]||0)+1;runs.push([A[a],A[i-1],len]);a=i;}
console.log(eligible,A[eligible],runs.length,hist,runs.filter(x=>x[2]===13));
```

## Three distinct archive lenses

- [Strong two-port state and fixed-port joint statistics](https://github.com/eliottcassidy2000/math/commit/9f2a9722ef3a01c5db9b97757bce488b99caa2c5): a named pair read does not substitute for the full state, and full present state may not retain a historical label.
- [Tournament eigenvector algebra and zero-mode information loss](https://github.com/eliottcassidy2000/math/commit/405245fb37e65e3cdb7b830ad994c61f0ec49604): a mode can disappear without preserving the previous trajectory. The exact integer merger here makes that distinction literal.
- [Finite automaton state cost of dense Sidon prefixes](https://github.com/eliottcassidy2000/math/commit/13e5f980e5d81698d6a4047dec520d2f9e77c7db): counting terminal equivalence classes and the extra historical labels gives separate state-cost bounds.
- Independent numeral 71: [Paley-seven four-run cyclotomic Smith observer](https://github.com/eliottcassidy2000/math/commit/75bd8b27b6dd17875ab6c06b563aaef9c88c7a9f) records split prime 71 with valuations (2,3), and a (Z/71)^15 nontrivial Smith part. This is unrelated to the prime endpoint of the nine-label history fiber.

All claims concern finite edited prime tapes; the origin-anchored conjecture for the actual infinite consecutive tape remains open.
