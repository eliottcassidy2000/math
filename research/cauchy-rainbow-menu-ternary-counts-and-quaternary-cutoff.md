# Exact five-menu counts in every ternary dimension, and the quaternary seven-menu cutoff

The [three-ternary-block obstruction](https://github.com/eliottcassidy2000/math/blob/02ef7c57543bfdda3add477a77e2dc74ad6a88ad/research/riemann-gilbreath-three-digit-pair-invisible-five-position-obstructions.md) sorts five menus by whether two words can serve all five. There are 378 obstructions in three dimensions, **546,912 in four**, and **388,872,900 in five**. An 11-term power sum gives the count in every dimension. For four digits per coordinate the analogous smallest obstruction consists of seven menus and requires **exactly six coordinates**.

## Why this is a rainbow test

For alphabet size q, attach an address a to the menu of words which differ from a at every coordinate. Any q−1 menus have a common word, since they forbid at most q−1 symbols per coordinate. Thus any 2q−2 menus admit two words. For 2q−1 menus, two words suffice iff some q menus have a common word: then the other q−1 share another word; conversely one of the two words must serve at least q menus. A chosen q-set has no common word iff at least one coordinate shows all q different symbols. Hence an obstruction at the earliest possible size is exactly a coordinate family separating every q-subset of the named menus. In particular every pair still intersects for q≥3. This connects the obstruction to perfect hashing without changing the original physical menu interpretation.

## Ternary count

Temporarily order the five addresses. In a single coordinate there are 3⁵=243 assignments. For each subset S of the ten triples, let b(S) be the number of assignments in which none of the triples in S is rainbow. Every triple must be rainbow in some coordinate. By inclusion–exclusion over the events that a named triple is never rainbow, the exact unordered count is

    N_d = (1/120) Σ_(S⊆binom([5],3)) (−1)^|S| b(S)^d.

The 120 factor is valid because no repeated pair of addresses can be in an accepted tuple: any triple containing that pair would fail in every coordinate. Compressing the 1024 terms by b(S) gives the following bases and respective coefficients, before division by 120:

    base: 243  189  153  147  135  129  123  111  105   99   93
    coef:   1  -10   30   15  -15  -10  -90  100   75 -135   39

Consequently a uniform ordered independent sample fails the rainbow test with probability 10(7/9)^d+O((17/27)^d). The proportion among unordered five-subsets has the same leading error, since coincidence of two addresses has probability O(3^(-d)). The contrast with two coordinates is exact: no five-menu obstruction fits there.

```js
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++)E.push([i,j,k]);
const f=Array(1024).fill(0);
for(let n=0;n<243;n++){
 let v=Array.from({length:5},(_,j)=>Math.floor(n/3**j)%3),M=0;
 E.forEach(([a,b,c],i)=>{if(v[a]!==v[b]&&v[a]!==v[c]&&v[b]!==v[c])M|=1<<i;});
 f[M]++;
}
const c=new Map();
for(let S=0;S<1024;S++){
 let k=0;for(let M=0;M<1024;M++)if(!(M&S))k+=f[M];
 const sign=S.toString(2).split("1").length%2?1:-1;
 c.set(k,(c.get(k)??0)+sign);
}
const T=[...c].filter(([,v])=>v).sort((x,y)=>y[0]-x[0]);
const N=d=>T.reduce((s,[k,v])=>s+BigInt(v)*BigInt(k)**BigInt(d),0n)/120n;

if([1,2,3,4,5].map(d=>String(N(d))).join()!=="0,0,378,546912,388872900")throw Error("counts");
```

## Quaternary cutoff

There are 35 four-subsets of the seven menu positions. A coordinate separates precisely the four-subsets meeting all four of its symbol classes. With class sizes summing to seven, the product of sizes is at most 8 (attained at 2,2,2,1). Therefore at least five coordinates are necessary. The exact cover search below rules out five and exhibits six. A seven-address witness consists of the columns of

    0 1 2 3 0 1 2
    0 1 2 0 3 2 3
    0 1 0 2 3 2 1
    0 0 1 2 3 3 2
    0 1 2 1 2 3 0
    0 1 1 2 2 3 3

For the lower bound enumerate the 350 unlabeled partitions of seven positions into four nonempty parts, with labels assigned in first-occurrence order. A non-surjective coordinate covers no four-subset, hence need not be tested. At every step a still-uncovered four-subset must be covered by at least one remaining partition; branch on all choices for the currently most constrained such subset. If r coordinates remain, a selected coordinate must cover at least |U|−8(r−1) of the uncovered set U, otherwise even the remaining maximum capacities cannot suffice. Memoization depends only on U and r; repeating coordinates never helps cover anything new. A search with allowance five therefore covers all possibilities with at most five coordinates, and its failure proves the lower bound.

```js
const E=[];for(let m=0;m<128;m++)if(m.toString(2).split("1").length===5)E.push(m);
const P=[];
function gen(v,s){
 if(v.length===7){
  if(s!==4)return;let M=0n;E.forEach((e,i)=>{let z=0;for(let j=0;j<7;j++)if(e>>j&1)z|=1<<v[j];if(z===15)M|=1n<<BigInt(i);});
  P.push([v,M]);return;
 }
 for(let j=0;j<=s&&j<4;j++)gen([...v,j],Math.max(s,j+1));
}gen([],0);
const full=(1n<<35n)-1n,pop=v=>{let n=0;while(v){v&=v-1n;n++;}return n};
const hit=E.map((_,i)=>P.map((p,j)=>p[1]>>BigInt(i)&1n?j:-1).filter(x=>x>=0));
function solve(d){
 let seen=new Set(),L=[];
 function go(U,r){if(!U)return L.slice();if(!r||pop(U)>8*r)return null;const k=U+":"+r;if(seen.has(k))return null;seen.add(k);
  const min=pop(U)-8*(r-1);
  let B;
  for(let i=0;i<35;i++)if(U>>BigInt(i)&1n){
   const C=hit[i].filter(j=>pop(P[j][1]&U)>=min);
   if(!C.length)return null;
   if(!B||B.length>C.length)B=C;
  }
  B.sort((a,b)=>pop(U&P[b][1])-pop(U&P[a][1]));
  for(const j of B){L.push(j);const x=go(U&~P[j][1],r-1);if(x)return x;L.pop();}
  return null;
 }
 const out=go(full,d);return [d,seen.size,out?.map(i=>P[i][0])??null];
}

const a=solve(5),b=solve(6);
if(P.length!==350||a[1]!==28054||a[2]||!b[2]||b[2].reduce((s,v)=>s|P.find(p=>p[0].join()===v.join())[1],0n)!==full)throw Error("quaternary cutoff");
```

The [marked rank-three hub card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-marked-large-prime-obstruction-rank.md) tracks exactly when separate guards suppress the last available digit. The [older tournament hypergraph investigation](https://github.com/eliottcassidy2000/math/commit/d6f708758ba5aefb8d9f64b1e3c795442d50198c) suggests counting hyperedges rather than projecting onto the pair graph. The [bridge set-cover card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/bridge-set-cover-single-charge-compression.md) supplies the exact cover interpretation for coordinates. These are menu-level results, not a prime-phase realization or a bound on actual prime runs.
