# Joint hub windows can cross, but cannot nest

The [single-window deck](https://github.com/eliottcassidy2000/math/blob/4c21cf86613af4289561e3e6e9127f4a4da7ab11/research/gilbreath-hub-reentry-forced-interior-window.md) fixes the only start of a passing ten-return window in a passing thirteen-return word: start 2, zero-based. What happens when we insist that *the same word* also pass shorter tests? The following is the exact joint deck, with each window checked against its own depth bank.

| Whole word length | Required window (length,start) | Extra length | Possible extra starts |
| ---: | :--- | ---: | :--- |
| 13 | (10,2) | 8 | 1 only |
| 13 | (10,2) | 9 | 1 or 4 |
| 15 | (13,2) | 8 | none |
| 15 | (13,2) | 9 | 0 or 6 |

Both of the shorter lengths geometrically cross the ten-window inside thirteen; none lie inside it. This also follows for containment from the [absence of valid eight- or nine-windows inside ten](https://github.com/eliottcassidy2000/math/blob/fc7080692a8f47bafe45e46b289d91ea48d3204e/research/gilbreath-hub-reopened-depths-no-window-heredity.md). The new information is exactly which crossing placements are possible on the same word.

At length thirteen, a word can pass **all three marks (10,2), (8,1), (9,4)** simultaneously, but replacing (9,4) by (9,1) makes those three tests inconsistent. Each of the two nine-windows is compatible with the ten-window on its own, but they cannot both accompany it. At length fifteen, the two possible nine-windows also cannot both accompany the required thirteen-window. A separate witness per pair of marks is therefore not a witness for the whole deck.

## Exact replay

Regenerate `blocks` from the [five-block basis](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) and load `prepare` and `witness` from the [full-bank replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md). Run these checks instead of its trailing loops. Each condition uses the prime's own existential starting phase, but intersects the masks on the **same physical word addresses**. The shifted mask procedure retains the entire long word and makes no extrapolation from pair feasibility. Search budget overrun fails the test rather than being interpreted as incompatibility. A nonempty output is further checked against the raw endpoints on every reported window.

```js
const cache=new Map();
const get=m=>{if(!cache.has(m))cache.set(m,prepare(blocks,m));return cache.get(m);};
function lift(n,m,s){
 const L=get(n),K=get(m),sh=BigInt(15*s),all=K.whole<<sh,ext=L.whole^all;
 return K.banks.map(([p,H])=>[p,H.map(b=>ext|(b<<sh))]);
}
function win(n,W){
 const S=get(n);return witness({...S,banks:[...S.banks,...W.flatMap(([m,j])=>lift(n,m,j))]},200000);
}

function check(n,S,good){
 const [w]=win(n,S);
 if(w==="cap"||(w!=="0")!==good)throw Error(JSON.stringify([n,S,w]));
 if(!good)return;
 const digits=w.split("").reverse().map(Number),W=[];
 for(let j=0;j<n;j++){
  const O=new Set();let at=5*j;
  for(const B of blocks){
   const a=B.length===1?0:[0,1,2].find(i=>digits[at]&(1<<i));
   if(B.length>1)at++;
   for(const o of B[a])O.add(o);
  }
  W.push([...O]);
 }
 for(const [m,s] of [[n,0],...S]){
  const D=new Set();for(let j=0;j<m;j++)for(const x of W[j+s])D.add(x+60060*j);
  for(const [p] of get(m).banks)
   if(new Set([...D].map(o=>o%p)).size===p)throw Error("bad concrete witness");
 }
}
for(const [n,base,m,want] of [
 [13,[[10,2]],8,[1]],[13,[[10,2]],9,[1,4]],
 [15,[[13,2]],8,[]],[15,[[13,2]],9,[0,6]]
])for(let j=0;j<=n-m;j++)check(n,[...base,[m,j]],want.includes(j));
for(const [n,S,g] of [
 [13,[[10,2],[8,1],[9,1]],false],
 [13,[[10,2],[8,1],[9,4]],true],
 [13,[[10,2],[9,1],[9,4]],false],
 [15,[[13,2],[9,0],[9,6]],false]
])check(n,S,g);
console.log("All named window intersections passed.");
```

The atlas's [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) distinction becomes literal here: a prime may choose a separate phase in each marked window, but it cannot substitute a different long word. The window model concerns sieve-compatible addresses, not consecutive-prime realizations.
