# The first two strict middle-passage deficits, at every number of passages

2026-12-10. The [odd-cycle middle-passage expansion](slack_seminar_chan_pak_middle_passages_dyadic_cycle_budget_20261210.md) gives a closed-form upper bound on the normalized gain supplied by a tournament middle block. This determines the first two strict levels below that bound, including every equality core, and gives a finite-core inverse bound for any bounded deficit. It is not a coverage theorem for arbitrary Chan–Pak targets.

Let \(H\) be the number of Hamilton paths of an \(m\)-vertex tournament, and \(b_j\) the number of ordered \(j\)-passage covers, with empty slots allowed. For integer \(j\ge2\) write
\[
            \delta_j=1+(H-1)j^{-2}-b_j/j^m,
            \qquad a_j=2(j^{-2}-j^{-4}).
\]
Appending neutral singleton ordinal components leaves both \(H\) and \(b_j/j^m\) unchanged. Below, a core consists only of the nonsingleton strong components.

| Normalized deficit | Exactly the allowed cores | Possible \(H\) |
|---|---|---|
| \(0\) | empty, one 3-cycle, or one strong four-vertex tournament | \(1,3,5\) |
| \(a_j\) | one strong five-vertex tournament with one directed 5-cycle (three isomorphism types) | \(9,11\) |
| \(2a_j\) | two 3-cycles in ordinal order, or one strong five-vertex tournament with two directed 5-cycles (two isomorphism types) | \(9,13,15\) |

There are no deficits in \((0,a_j)\) or \((a_j,2a_j)\). Thus Hamilton count **9** is the first allowing genuinely different normalized passage counts. At the same six-vertex size one can use the five-vertex \(H=9\) core plus a singleton, or two triangle blocks; their \(b_2\) are respectively **168** and **144**. Padding both with the same number of singleton components preserves the difference in the normalized gain while fixing size and start together.

## Proof

By [Grinberg–Stanley's Rédei–Berge expansion](https://arxiv.org/abs/2307.05569), a nonempty packing of \(k\) directed odd cycles on \(s\) vertices contributes \(2^k\) to \(H\) and \(2^k j^{k-s}\) to \(b_j/j^m\). Consequently its contribution to \(\delta_j\) is
\[
                          2^k\bigl(j^{-2}-j^{-(s-k)}\bigr).
\]
The only zero terms come from single triangles. A single 5-cycle costs \(a_j\); a pair of disjoint triangles costs \(2a_j\); any other packing with two or more cycles costs more than \(2a_j\). A single odd cycle of length at least seven costs strictly more than \(a_j\), and forces a 5-cycle in the same strong component by [Moon's vertex-pancyclic theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5D7CCBE66AB07BB3F90F771D1CD3CD08/S0008439500052875a.pdf/on-subtournaments-of-a-tournament.pdf), so cannot occur at total deficit at most \(2a_j\).

Zero deficit thus means no strong component of size at least five, and at most one component with a triangle. At \(a_j\) the unique 5-cycle must account for every vertex of its component, by vertex-pancyclicity. No other strong component can contain a triangle, since that would give a disjoint triangle pair. At \(2a_j\), either there are no 5-cycles and exactly one disjoint triangle pair, forcing exactly two triangle components, or there are exactly two 5-cycles and no disjoint triangle pair. In the latter case both 5-cycles are in the same strong component (two components would give a disjoint triangle pair), of order five or six. The exact small replay below shows that a strong six-vertex tournament with just two 5-cycles **always** has a disjoint triangle pair, eliminating order six. The same replay classifies the five-vertex cores, using lexicographic masks under all relabelings.

For the smallest-H claim, any strong component of order at least five contains a strong induced five-vertex tournament (take the vertices of a 5-cycle). It has at least three triangles: its degrees lie between one and three with sum ten, and the number of transitive triples \(\sum_v\binom{d^+(v)}2\) is at most seven. Its triangles and a 5-cycle already contribute at least nine to \(H\). Any two nontrivial strong components contribute at least nine by ordinal multiplication. At lower counts the core is therefore one of the zero-deficit types and all passage coefficients are determined after normalization.

## A finite stability inverse

If \(\delta_j/a_j\le R\), at most \(R\) directed 5-cycles and \(R/2\) disjoint triangle pairs occur, counting actual cyclic orderings and packings. There are at most
\[
                            s\le(1+\sqrt{1+4R})/2
\]
nonsingleton strong components, since choosing a triangle in each contributes \(\binom{s}{2}\) pairs. Every vertex in a strong component of size at least five is covered by some 5-cycle. Thus the entire core has at most \(5R+4s\) vertices. This bounds a finite census of all passage profiles within a fixed normalized error of the upper bound, uniformly in the unpadded size and in \(j\ge2\). The finite inverse is for middle-block passage profiles, distinct from a fixed arc gain or fixed starting count census.

## Exact replay

Enumerate the five- and six-vertex boards, checking the joint presence of 5-cycles and disjoint triangles. By Moon, the 5-cycles cover all vertices in a strong tournament of these orders, and at these two orders such coverage also implies strong connectivity.

```js
function P(a){return a.length===0?[[]]:a.flatMap((x,j)=>P(a.filter((_,k)=>k!==j)).map(y=>[x,...y]));}
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function count(n){
 const ind=Array.from({length:n},()=>Array(n).fill(-1)), pairs=[], ar=Array.from({length:n},(_,i)=>i),per=P(ar);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ind[i][j]=ind[j][i]=pairs.length;pairs.push([i,j]);}
 const step=(bits,a,b)=>((bits>>ind[a][b])&1)===(a<b?1:0);
 function circ(k){
  const c=[];
  for(let s=0;s<1<<n;s++)if(pop(s)===k){
   const [v,...tail]=ar.filter(x=>s>>x&1);
   for(const l of P(tail)){
    const q=[v,...l];let o=0,z=0;
    for(let j=0;j<k;j++){const a=q[j],b=q[(j+1)%k];if(a<b)o|=1<<ind[a][b];else z|=1<<ind[a][b];}
    c.push([s,o,z]);
   }
  }
  return c;
 }
 const C3=circ(3),C5=circ(5);
 const D={min:999,one:0,two:0,oneMasks:new Set,twoMasks:new Set};
 for(let x=0;x<1<<pairs.length;x++){
  let f=0,states=0;
  for(const [u,o,z] of C5)if((x&o)===o&&!(x&z)){f++;states|=u;}
  if(states!==(1<<n)-1)continue;
  D.min=Math.min(f,D.min);
  const tri=C3.filter(([_,o,z])=>(x&o)===o&&!(x&z));
  const d=tri.some(([s],i)=>tri.slice(i+1).some(([t])=>!(s&t)));
  if(d||f>2)continue;
  let y=Infinity;
  for(const p of per){let k=0;pairs.forEach(([a,b],j)=>{if(step(x,p[a],p[b]))k|=1<<j;});y=Math.min(y,k);}
  if(f===1){D.one++;D.oneMasks.add(y);}
  if(f===2){D.two++;D.twoMasks.add(y);}
 }
 return {n,...D,oneMasks:[...D.oneMasks],twoMasks:[...D.twoMasks]};
}
const q=[count(5),count(6)];
if(q[0].oneMasks.sort((a,b)=>a-b).join()!=="8,10,12"||q[0].twoMasks.sort((a,b)=>a-b).join()!=="41,76"||q[1].two!==0||q[1].min!==2)throw Error(q);
console.log(q);
```
