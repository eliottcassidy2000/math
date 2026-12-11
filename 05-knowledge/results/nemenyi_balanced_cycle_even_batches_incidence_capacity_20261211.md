# Four and six local pairs: an exact capacity proof by incidence counts

**Proved.** In the [spent-lie balanced-cycle model](nemenyi_balanced_cycle_local_grouped_cleanup_exact_20261211.md), assume later batches can resolve B candidates. One batch of b=4 or b=6 simultaneous pair reads, each spanning at most w cyclic edges, has exact initial capacity as follows. Write b=2m.

| Range | Capacity |
|---|---:|
| w≤B | B+bw |
| B≤w≤2B | (m+1)B+mw |
| 2B≤w≤3B | (m+3)B+(m−1)w |
| w≥3B | 2bB |

The same proof establishes the same formula for **every even b≥4** outside the possible gap 5B/2<w<3B. This independently checks the four- and six-query cases of [Gauss's concurrent full formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797018891293859); inside that range it handles missing private outcomes by an incidence and parity-slot inequality rather than a rearrangement. Every capacity construction keeps each surviving candidate list contiguous, so can be composed with later local batches. This is for arc-range queries in the quotient, not arbitrary physical grouped supports.

## Construct the four phases on a single line

Mark each pair by a short interval; its bit is membership of the repair position in that interval. Put one empty word chunk of size B outside the queries.

- For w≤B use disjoint private chunks of width w; distinct singletons and the empty word achieve B+bw.
- For B≤w≤2B let each query have a private chunk of size B. Couple consecutive queries in pairs with overlap w−B; these m overlap chunks have distinct two-query signatures.
- For 2B≤w≤3B use private chunks of size B. Lay the pair queries in a chain and alternate consecutive overlap sizes B,w−2B,B,w−2B,…,B. The lengths of interior intervals are at most w. The m large and m−1 small overlaps give the displayed capacity.
- For w≥3B use the same chain with all private and overlap chunks of size B.

The indicated chunks appear in order between the starts and ends of the intervals. Each distinct signature occupies just one chunk. For a smaller initial interval, delete a suffix of the pattern and restrict every query (dropping empty ones); the remaining query intervals are no longer and the nonempty solution chunks stay contiguous. A query may be unused when no more information is needed.

## Two incidence bounds and the missing singleton

Let V be the number of candidates. A successful batch must have at most B candidates with any given membership word. Each query contributes ≤w incidences, counting occurrences of its bit. At most B·b candidates have singleton words and at most B are empty. This proves `2V−(b+2)B≤bw`; the union-of-arcs bound gives V≤B+bw, and at most 2b cyclic cutpoints give V≤2bB. These settle all but (2B,3B).

In that interval, if the empty word is absent, or if at least two singleton words are absent, use the better incidence bound `2V−bB≤bw`, hence V≤m(w+B). This is no greater than the chain capacity since their difference is 3B−w.

If there is an empty position, cut the circle there. Every short tested arc is now a linear interval. When every singleton signature is present, every interval has a private position. In particular starts and ends have the same strict order (an inner interval could not be private otherwise), and nonneighboring queries cannot overlap: any such overlap would cover the entire intermediate interval by their union. Thus only consecutive overlaps a₁,…,a_(b−1) occur. Count query capacities w of the m−1 even-numbered intervals 2,4,…,b−2; they pay for all overlaps except the last, and for their own singleton chunks. The unpaid m+1 singletons, last overlap, and empty chunk cost at most (m+3)B. This proves the upper bound without needing to saturate the singletons.

Exactly one missing singleton is the only remaining case. The plain incidence bound now gives `V≤m w+(m+1/2)B`, which suffices up to w=5B/2. For the sharper bound, cut again at an empty position. Sweep across the 2b interval endpoints, resolving simultaneous toggles one by one in any fixed order. The observed membership words are a subset of the resulting path of words. Only the b−1 interior even steps can represent nonempty even-cardinality words. Thus the combined mass of empty, singleton and doubleton words is at most

    B+(b−1)B+(b−1)B=(2b−1)B.

All remaining mass costs at least one extra incidence beyond the two-per-nonempty-word bound. Consequently

    bw ≥ 2V−(b+1)B + max(0,V−(2b−1)B) ≥ 3V−3bB,
    V ≤ bB+bw/3.

Subtracting this upper bound from the chain capacity gives `(m/3−1)(w−3B)`, nonnegative throughout the interval when m=2 or 3. This closes the missing case for four and six queries. The parity-slot proof alone does not settle the top part of the window for larger even batches.

## Replay

Check 2,340 exact chain constructions across even widths 4 through 14, including the wider cases where the formula here is a lower bound. Compare the four- and six-query formulas to exhaustive small cyclic batch searches in 135 models.

```js
function cap(b,B,w){
 const m=b/2;
 if(w<=B)return B+b*w;
 if(w<=2*B)return (m+1)*B+m*w;
 if(w<=3*B)return (m+3)*B+(m-1)*w;
 return 2*b*B;
}
function masks(b,B,w){
 const A=[...Array(B).fill(0)];
 let s=w<=B?w:B;const O=[];
 for(let i=0;i<b-1;i++)O.push(w<=B?0:w<=2*B?(i%2?0:w-B):w<=3*B?(i%2?w-2*B:B):B);
 for(let i=0;i<b;i++){
  A.push(...Array(s).fill(1<<i));
  if(i<b-1)A.push(...Array(O[i]).fill((1<<i)|(1<<(i+1))));
 }
 return A;
}
let built=0;
for(let b=4;b<=14;b+=2)for(let B=1;B<=12;B++)for(let w=1;w<=5*B;w++){
 const Q=masks(b,B,w),used=new Map();
 if(Q.length!==cap(b,B,w))throw Error("size");
 for(const x of Q)used.set(x,(used.get(x)??0)+1);
 if([...used.values()].some(x=>x>B))throw Error("overcrowded");
 for(let i=0;i<b;i++){
  const loc=[];for(let j=0;j<Q.length;j++)if(Q[j]>>i&1)loc.push(j);
  if(loc.length>w||loc.at(-1)-loc[0]+1!==loc.length)throw Error("not local");
 }
 built++;
}
let checked=0;
for(let k=3;k<=10;k++)for(let b of [4,6])for(let w=1;w<=Math.min(k-1,b===4?4:2);w++)for(let B=1;B<=3;B++){
 const P=[0];
 for(let i=0;i<k;i++){let a=0;for(let d=0;d<w;d++){a|=1<<((i+d)%k);P.push(a);}}
 const visit=(start,d,cur)=>{
  const cnt=new Map();for(const s of cur)cnt.set(s,(cnt.get(s)??0)+1);
  if([...cnt.values()].every(z=>z<=B))return true;
  if(!d||[...cnt.values()].some(z=>z>B*(1<<d)))return false;
  for(let i=start;i<P.length;i++)if(visit(i+1,d-1,cur.map((s,j)=>(s<<1)|((P[i]>>j)&1))))return true;
  return false;
 };
 if(visit(0,b,Array(k).fill(0))!==(k<=cap(b,B,w)))throw Error([k,b,B,w]);
 checked++;
}
console.log({built,checked});
```
