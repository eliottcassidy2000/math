# Which slot-ten periods permit just one exception?

At sharp five-gram width 15, read a fixed bit of half-gap 10 in addition to the pinned five-gram record, and use it to decide the first leading-one failure. A background period M need not be the least period of the background. The periods admitting **just one finite exception** are exactly:

| Admissible pair model | Periods with one exception |
|---|---|
| Common allowed start at each prime | Multiples of 15, 55, or 65 |
| Separate allowed starts at each prime | Multiples of 15 |

The exception is always at 2. This strengthens the [least-period and exception counts](https://github.com/eliottcassidy2000/math/blob/06e299dfbb5a82f001d3e951a970979cd15f2dc4/research/gilbreath-fivegram-slot-ten-minimal-period-five-and-all-four-optimal-bits.md) and [Hardy's Pareto frontier](https://github.com/eliottcassidy2000/math/blob/145ebe5363e76e7349b9a41b9d3cd716a328d69e/research/hardy-gilbreath-fivegram-eventual-period-exception-frontier.md): periods 55 and 65 are dominated by 15 if period size is the only cost, but they are the new ways to omit the prime 3 while keeping one exception. Nothing here asserts actual consecutive-prime realization.

## Lower bound

Hardy's common-wheel rays force every admissible period to be divisible by 5. The common-wheel 2-ray forces the patch at 2 at every period. Write c(x) for the actual bit and b(x) for the periodic background. The literal common-wheel 4 versus 10 conflict requires c(4)≠c(10).

Use the two rays anchored at 4 and 16, from the prior note. The first can pump its free entry at 51 toward arbitrarily large x congruent to 16 modulo M, provided 3 does not divide M: at 3 keep the old residue 51, at every other prime through 31 put the free entry at 16 modulo p. The second uses anchor 16 and free entry initially 45. With separate starts it can likewise pump to arbitrarily large x congruent to 10 modulo M if 3 does not divide M. Keep the old residue 45 at 3, and put the free entry at 10 modulo every other p. With common starts the same step works provided 11 and 13 are also absent from M: at those two primes keep the old residue 45. The replay checks common or separate admissibility for each specified choice; primes above 31 have more residues than the two sets have sites. CRT makes the congruence modulo M compatible with all the constrained prime digits, and taking x sufficiently large preserves the certified affine first failures. Only the two marked slot values change; the two records still agree within each pair.

Thus, in the asserted excluded periods, the rays force c(4)≠b(16) and c(16)≠b(10). With the only exception at 2 this forces c(4)=c(10), contrary to the literal conflict. This leaves the stated possible divisibilities.

## Upper bound

Period 15 was already proved with separate starts. For 55 and 65, take the 22 necessary literal first-hit patterns from the [width-fifteen replay](https://github.com/eliottcassidy2000/math/blob/3fea0765d336d08c940fc0f5a37f38c06815c32d/research/gilbreath-fivegram-slot-ten-sharp-ordered-quantizers.md), and test the residue of the free gap within each pattern at the two prime factors. Use a common allowed residue for the two candidate starts at each of those primes. Other free labels may take any residues compatible with the same pattern. This relaxed graph contains every relevant actual collision. Separate the special value 2 from the residue class 2.

For period 55 return 1 on residues {1,6,8,10,11,16,26,31,36,41,51}; for period 65 use {1,6,8,10,11,16,21,26,31,36,41,46,51,56,61}. In both cases return 1 also at actual half-gap 2. The replay checks the resulting coloring on all 42 or 62 edges of the respective relaxed graph. Thus the specified periods and all their multiples work in the common-start model.

The shared-versus-separate contrast follows the [four-gram period/exception frontier](https://github.com/eliottcassidy2000/math/blob/d51f25947600ed3fb336a9585ada174c182d74ce/research/gilbreath-fourgram-period-exception-frontier-shared-vs-separate.md), but the obstruction moves to primes 11 and 13. The atlas's [across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) suggested retaining the same free label; its [mixed-wheel route](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/mixed-wheel-circular-window-decoding.md) suggested the CRT transfer, and [the apex-band conflict order](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/apex-band-conflict-order.md) suggested checking the possible edges after quotienting. Here actual signed fold heights, not a quotient or a periodic approximation, certify the infinite rays.

## Replays

For the lower bound use the definitions of `offsets` from the width-fifteen replay and `ray` from the least-period replay.

```js
const W=[[[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2],[6,5],[16,45]],[[1,2,4,8,16,2,4,8,16,51,8,16,2,4,8],[1,2,4,8,16,51,8,16,2,4,8,16,2,4,8],[6,5],[4,51]]];
const primes=[2,3,5,7,11,13,17,19,23,29,31];
function permitted(A,B,p,joint){ const xs=[A,B].map(w=>offsets(w).map(x=>x%p));return joint?new Set(xs.flat()).size<p:xs.every(z=>new Set(z).size<p);}
for(const [A,B,D,[anchor,x]] of W){
 const target=anchor===4?16:10;
 if(!ray(A.slice(0,D[0]+1),x,D[0],10000)||!ray(B.slice(0,D[1]+1),x,D[1],10000))throw Error("ray");
 for(const shared of [true,false])for(const p of primes){
  const residue=p===3||shared&&anchor===16&&[11,13].includes(p)?x:target;
  const f=w=>w.map(t=>t===x?residue:t);
  if(!permitted(f(A),f(B),p,shared))throw Error("lower "+p);
 }
}

```

For the upper bound use `R` from the width-fifteen replay, followed by:

```js

function local(A,B,W,p,j,v,joint){
 const t=W.map(x=>x===null?-1:x%p);t[j]=v%p;
 function mask(a){let s=0,m=1;for(let i of a){s=(s+t[i])%p;m|=1<<s;}return m;}
 const top=(1<<p)-1;
 function rec(i){if(i===t.length)return joint?(mask(A)|mask(B))!==top:mask(A)!==top&&mask(B)!==top;
 if(t[i]>=0)return rec(i+1);for(let x=0;x<p;x++){t[i]=x;if(rec(i+1)){t[i]=-1;return true;}}t[i]=-1;return false;}
 return rec(0);
}
function edges(M,P,joint){
 const E=new Set, V=M;const aNode=x=>x===2?V:x%M;
 for(const [a,b,W] of R){let i=a[9],j=b[9];if(W[i]!==null&&W[j]!==null){E.add([aNode(W[i]),aNode(W[j])].sort((a,b)=>a-b).join());continue;}if(W[i]===null)[i,j]=[j,i];
  for(let x=0;x<M;x++)if(P.every(p=>local(a,b,W,p,j,x,joint)))E.add([aNode(W[i]),x].sort((a,b)=>a-b).join());
 }
 return [...E].map(x=>x.split(",").map(Number));
}
for(const [M,P,L] of [[55,[5,11],[1,6,8,10,11,16,26,31,36,41,51]],[65,[5,13],[1,6,8,10,11,16,21,26,31,36,41,46,51,56,61]]]){
 const bit=x=>+(x===M||L.includes(x));
 const E=edges(M,P,true);
 if(E.length!==(M===55?42:62)||E.some(([x,y])=>bit(x)===bit(y)))throw Error("upper "+M);
}

```
