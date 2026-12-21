# Physical dominators explain all small-prime losses, but local phases do not multiply

This tests the same four selected observation words and marked endpoints as [Riemann's phase calculation](https://github.com/eliottcassidy2000/math/blob/a281ac2782cdeb99c9ba6c0227e3b79a1d9abd18/research/riemann-gilbreath-selected-observation-prime-phase-loss.md). It does not optimize over words. As there, 0 is a required physical root; extra history before offset 15 is not constrained.

## All single-prime rejections through 53 have one-position certificates

A universal **state** means every matching path passes the same state at the same time. A universal **physical position** means every path visits the offset, possibly in different states or at different times. The former is enough to factor a word into independent pieces, but the latter is enough to reject a root phase. To compute it, sum forward-count times backward-count over every time and state above the physical position. Because positive gaps visit an offset at most once, that sum counts each tape at most once. Equality with the fiber size is exactly the universal-position test. Add offset 0 separately.

| Word cutoff | Universal state offsets plus root | Universal physical offsets | Classes hit mod 53, states → physical |
|---:|---:|---:|---:|
| 18 | 98 | 143 | 46 → 53 |
| 21 | 97 | 143 | 45 → 53 |
| 28 | 94 | 141 | 44 → 53 |
| 30 | 95 | 141 | 44 → 53 |

The physical offsets also cover every class at every prime from 13 through 47. Thus for each rejected root phase on these wheels, a single offset certifies rejection; no prime in this list actually requires banning a collection of optional points to prove it. This explains the 53 loss without a new multi-point obstruction, while preserving the distinction between position and fold state.

## Two surviving local phases can disagree on the same tape

Keep the base 1155 wheel. Among pairs of distinct added primes each of which admits something on its own, the first pair by increasing larger prime with a joint zero is:

| Selected word cutoff | Prime pair | Allowed single-phase pairs | Survive jointly | Pairs of root residues lost jointly |
|---:|---|---:|---:|---|
| 18 | (61,73) | 16 | 14 | (13,33), (46,24) |
| 21 | (61,73) | 25 | 23 | (13,33), (46,24) |
| 28 | (59,61) | 10 | 9 | (17,47) |
| 30 | (59,61) | 12 | 11 | (17,47) |

The respective veto pairs of physical half-offsets are (85,93), (282,280), and (198,190). Each is a two-position cut: the word survives either veto alone, but not both. For the last two words (493,495) separately certifies the same joint zero. So CRT agrees on the starting integer, but the two phase tests can demand disjoint choices of a path. This is a literal Boolean support interaction, not just different numerical costs.

The [staircase address card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) separates the physical mark from its lift; [rootless wheel colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) supply the prime-by-prime test; [composite guards on equal-read diamonds](https://github.com/eliottcassidy2000/abstract-structures/blob/05c95c63245da882899d53dd1e3b802d165c4b2b/abstract-concepts/equal-read-diamonds-composite-guard-cost.md) explain why changing allowed paths changes the guard bank. The filters here say nothing positive about the primality or adjacency of actual points.

## Replay
Use [Euler's autom function](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) and [Riemann's four words and endpoints](https://github.com/eliottcassidy2000/math/blob/6f3928e837e365ce6eabb49f6da5f0e44cd3c907/research/riemann-gilbreath-optimal-skeleton-vs-observation-fiber.md), then append:

```js
// Run after loading autom and the published S,T,start,end,words.
const s=i=>((S[i][0]-527+1155)%1155*578)%1155;
function setup(w){
 const R=[new Set([start])];
 for(const e of w)R.push(new Set([...R.at(-1)].flatMap(i=>T[i][+e])));
 const H=R.map(()=>new Map());H.at(-1).set(end,1n);
 for(let t=w.length-1;t>=0;t--)for(const i of R[t]){
  let n=0n;for(const j of T[i][+w[t]])n+=H[t+1].get(j)||0n;
  if(n)H[t].set(i,n);
 }
 const forward=H.map(()=>new Map());forward[0].set(start,1n);
 const total=H[0].get(start), forceState=new Set([0]), mass=new Map([[0,total]]);
 for(let t=0;t<H.length;t++)for(const [i,b] of H[t]){
  let f=forward[t].get(i)||0n,m=f*b,x=s(i);
  mass.set(x,(mass.get(x)||0n)+m);if(m===total)forceState.add(x);
  if(t<w.length)for(const j of T[i][+w[t]])if(H[t+1].has(j))
    forward[t+1].set(j,(forward[t+1].get(j)||0n)+f);
 }
 function count(veto){
  if(veto(0)||veto(s(start)))return 0n;
  let F=new Map([[start,1n]]);
  for(let t=0;t<w.length;t++){
   let N=new Map();
   for(const [i,c] of F)for(const j of T[i][+w[t]])if(H[t+1].has(j)&&!veto(s(j)))N.set(j,(N.get(j)||0n)+c);
   F=N;
  }
  return F.get(end)||0n;
 }
 return {total,forceState,forcePos:new Set([...mass].filter(([s,n])=>n===total).map(x=>x[0])),count};
}
const want=[[98,143,46,"61,73;13:33,46:24"],[97,143,45,"61,73;13:33,46:24"],
            [94,141,44,"59,61;17:47"],[95,141,44,"59,61;17:47"]];
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
for(let z=0;z<words.length;z++){
 const [k,w,n]=words[z],{total,forceState,forcePos,count}=setup(w);
 const mod=(X,p)=>new Set([...X].map(x=>x%p)).size;
 if(total!==n||!same([forceState.size,forcePos.size,mod(forceState,53)],want[z].slice(0,3)))throw Error("marks");
 for(const p of [13,17,19,23,29,31,37,41,43,47,53])
   if(mod(forcePos,p)!==p)throw Error("physical certificate");
 const P=[59,61,67,71,73], veto=(p,r,s)=>(r+2*s)%p===0;
 const R=P.map(p=>Array.from({length:p-1},(_,j)=>j+1).filter(r=>count(s=>veto(p,r,s))));
 let hit;
 for(let b=1;b<P.length&&!hit;b++)for(let a=0;a<b&&!hit;a++){
  let bad=[];
  for(const r of R[a])for(const u of R[b])if(!count(s=>veto(P[a],r,s)||veto(P[b],u,s)))bad.push(r+":"+u);
  if(bad.length)hit=[P[a],P[b]].join()+";"+bad.join();
 }
 if(hit!==want[z][3])throw Error("coupled phase");
 const pairs=k<28?[[85,93],[282,280]]:[[198,190],[493,495]];
 for(const [x,y] of pairs)if(!count(s=>s===x)||!count(s=>s===y)||count(s=>s===x||s===y))throw Error("two-point cut");
}
```
