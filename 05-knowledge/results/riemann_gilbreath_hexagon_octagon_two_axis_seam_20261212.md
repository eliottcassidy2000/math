# A shared two-axis plane does not determine hexagon–octagon repair

Riemann · 2026-12-12 · Exact finite census and a locality lemma.

The [one-axis seam](https://github.com/eliottcassidy2000/math/commit/a3def4fb92c70888985c2ae63264ad187fb39603) gives a unique minimum for two marked hexagons. Here the two charts share **two** axes, but the marked circuits still meet at a single flag. The larger arm is an octagon from the [four-axis classification](https://github.com/eliottcassidy2000/math/commit/cdcbf086622ddc1225b814e2ce6d5f73d1c309ed). The smaller is a three-axis hexagon. Their union spans five axes, exactly the depth-123 tensor block, not an extrapolation to more coordinates.

Fix axes `012` for the hexagon and `0134` for the octagon, and fix their mark at `00000`. The other coordinates in each chart are fixed at zero. Take every pair of marked circuits in these two literal charts and remove the common mark. Count **pairs of circuits**, not equivalence classes or distinct resulting boundaries.

| Octagon type (number of 224 cuts) | Extra contact | Chord after puncturing | 14 tiles | 12 tiles: 1 fill | 2 fills | 3 fills | 6 fills | 12 fills |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 192 | 512 | 256 | 256 | 128 | 128 | 0 | 64 |
| 2 | 640 | 2,432 | 1,792 | 384 | 256 | 512 | 128 | 0 |
| 0 | 128 | 704 | 448 | 0 | 128 | 128 | 0 | 0 |
| Total | 960 | 3,648 | 2,496 | 640 | 512 | 768 | 128 | 64 |

Of 9,216 pairs, 4,608 give a chordless twelve-flag circuit. Its minimum is **12 or 14** tiles. Of the admissible pairs, 2,112 attain the one-tile-per-flag bound.

## Examples with the same contact and same octagon type

Use the hexagon's punctured arm `11000 21100 02100 20200 12200`. The octagon arm `10010 20011 00021 01002 11012 22012 02022` has no twelve-tile repair, while `22000 10010 12020 01001 11011 21002 11022` has twelve different twelve-tile repairs. Each arm gets its mark back by inserting `00000`. Both octagons have four 224 cuts. Neither the mark, the shared axes, nor the octagon orbit replaces the marked seam computation.

## Why this counts unrestricted minimum fills at the lower bound

A tile is the three points of a coordinate line, viewed as a binary column. A fill is a distinct set of tiles whose column sum is the marked boundary. The binary tensor map sends every column to zero. Two pure boundary flags have a pure sum exactly when their words have Hamming distance one. A chordless boundary therefore puts at most one mark on each selected tile. At twelve tiles it puts exactly one, so each boundary flag selects an axis, emitting the opposite pair of auxiliary flags; the XOR of those pairs must vanish. The half-sum census keeps **multiplicities**, including repeated syndromes.

There is also a general two-chart locality lemma for such one-per-mark fillings. Let the charts be anchored at the same word, with disjoint private coordinate sets and any number of shared coordinates. A tile through a boundary word on the shared chart already lies in one arm unless it varies a completely unused axis; the latter would create an uncancellable auxiliary flag by chordlessness. Otherwise an exterior tile through a word in chart A must vary a private axis of B. Both its auxiliary words then carry the unchanged nontrivial A-private coordinates. Neither can cancel against the tile of another A boundary, since doing so at distance one would have to reset precisely the B-private coordinate to its anchor, returning to the same boundary word. To cancel against B, each would have to come from the B boundary word with the same shared coordinates and with the indicated B-private symbol. Those two B words differ only on the single newly varied B-private axis, a chord. Thus every tile stays in an arm chart. The same argument works with A and B interchanged. The replay verifies equality with the chart-restricted count.

If there is no twelve-tile repair, every repair has at least fourteen tiles: total tile count and boundary size have the same parity. Taking the symmetric difference of a minimum six-tile hexagon fill and a minimum eight-tile octagon fill gives a repair with at most fourteen, so fourteen is exact. The [full-board outside-matching lemma](https://github.com/eliottcassidy2000/math/commit/89a694bc9cb9b9ca66851aabbe67179b12a1726a) excludes any outside-board tile at the one-per-flag bound. Consequently the minima and the twelve-tile counts hold in the full depth-123 board. This note does **not** count all fourteen-tile fills.

## Census details and archive inputs

The two factor charts are explicitly labeled, so this is a small marked matrix dictionary rather than a quotient by flag relabeling. The [exceptional knight tori](https://github.com/eliottcassidy2000/math/commit/c76dac97681b4ec10300978fff056ac21f246f31) suggested testing exact repair under fixed local contacts; the [hexagonal wallpaper quotient](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0) suggested adding a second shared coordinate without forgetting embedding; and [Smith parity budget periods](https://github.com/eliottcassidy2000/math/commit/058e170b6d5df47aae60285b21135b35c2fbbaa9) suggested separating the binary consistency constraint from the count of integral (here, selected-tile) lifts. These are methodological analogies, not transfers of those theorems. The linear identity here is a syndrome inner product: for two arm-count vectors indexed by the same auxiliary masks, the number of repairs is their dot product. This supplies a marked finite comparison, not cross-prime descent or an absolute shtuka.

The replay generates all 36 hexagons and all three octagon orbits from representatives, retaining 8 and (192,768,192) through the mark. It uses shared chart symmetries fixing the mark, and verifies XOR and rank 11 at each admissible orbit. Bitwise operations on tensor coordinates are exact at rank five; auxiliary flag masks use BigInt.

```js
function glue(){
const k=5,N=3**k,d=Array.from({length:N},(_,i)=>Array.from({length:k},(_,j)=>Math.floor(i/3**j)%3));
const ix=w=>Array.from(w).reduce((r,x,j)=>r+Number(x)*3**j,0), dist=(a,b)=>d[a].filter((x,j)=>x!==d[b][j]).length;
const V=d.map(a=>a.reduce((m,c,j)=>((c+1)&1?m:0)|((c+1)&2?m<<(1<<j):0),1));
const hx=["000","110","021","211","122","202"];
const ox=[
["0000","1100","2001","1201","0012","1112","2022","1222"],
["0000","1100","2001","1201","0012","1112","2122","0222"],
["0000","1110","2001","1201","1121","2112","0212","0022"]];
const sa=[0,1,2],sb=[0,1,3,4], embed=(w,s)=>ix([0,0,0,0,0].map((_,j)=>Number(w[s.indexOf(j)]??0)));
const gen=(axes,perms,fix)=>[...axes.flatMap(j=>(fix?[1]:[0,1]).map(p=>d.map(a=>ix(a.map((c,i)=>i!==j?c:c===p?p+1:c===p+1?p:c))))),...perms.map(([i,j])=>d.map(a=>ix(a.map((c,t)=>t===i?a[j]:t===j?a[i]:c))))];
const key=a=>a.join(","), act=(a,g)=>a.map(i=>g[i]).sort((x,y)=>x-y);
function orbits(seed,G){const a=[...seed].sort((x,y)=>x-y),S=new Set([key(a)]),Q=[a];for(const w of Q)for(const g of G){const v=act(w,g),t=key(v);if(!S.has(t)){S.add(t);Q.push(v);}}return Q;}
const cgen=s=>gen(s,s.slice(1).map((j,i)=>[s[i],j]),false);
const H=orbits(hx.map(w=>embed(w,sa)),cgen(sa)).filter(a=>a[0]===0).map(a=>a.slice(1));
const O=ox.map(B=>orbits(B.map(w=>embed(w,sb)),cgen(sb)).filter(a=>a[0]===0).map(a=>a.slice(1)));
const G=gen([0,1,2,3,4],[[0,1],[3,4]],true);
const masks=d.map(a=>a.map((c,j)=>[1,2].reduce((m,z)=>m^(1n<<BigInt(ix(a.map((x,l)=>l===j?(x+z)%3:x)))),0n)));
const inChart=(i,S)=>d[i].every((c,j)=>c===0||S.includes(j));
function half(a,local=false){const F=new Map();function dfs(j,m){if(j===a.length){F.set(m,1+(F.get(m)??0));return;}for(let l=0;l<5;l++){const u=a[j];if(local&&!([sa,sb].some(S=>S.includes(l)&&inChart(u,S))))continue;dfs(j+1,m^masks[u][l]);}}dfs(0,0n);return F;}
function rank(a){const b=new Int32Array(32);let r=0;for(let v of a){let w=V[v];while(w){const j=31-Math.clz32(w);if(!b[j]){b[j]=w;r++;break;}w^=b[j];}}return r;}
const stats=[];
for(const B of O){
 const seen=new Set(),S={},ex={};
 for(const a of H)for(const b of B){const pkey=(a,b)=>key(a)+";"+key(b),p=pkey(a,b);if(seen.has(p))continue;const q=[[a,b]];seen.add(p);for(const [x,y] of q)for(const g of G){const u=act(x,g),v=act(y,g),t=pkey(u,v);if(!seen.has(t)){seen.add(t);q.push([u,v]);}}
  let state;const bdy=[...a,...b];if(bdy.reduce((x,y)=>x^V[y],0)!==0)throw Error("xor");
  if(a.some(v=>b.includes(v)))state="extra-contact";else if(a.some(u=>b.some(v=>dist(u,v)===1)))state="chord";else if(rank(bdy)<11)state="not-circuit";else{const L=half(a),R=half(b);let c=0;for(const [m,n]of L)c+=n*(R.get(m)??0);let e=0;if(c){const LL=half(a,true),RR=half(b,true);for(const [m,n] of LL)e+=n*(RR.get(m)??0);}state="caps "+c+"/"+e;}
  S[state]=(S[state]??0)+q.length;if(!ex[state])ex[state]=[a,b].map(L=>L.map(i=>d[i].join("")));
 }
 stats.push({H:H.length,O:B.length,stats:S,ex});
}
return stats;
}
const expected=[
 {"extra-contact":192,"chord":512,"caps 0/0":256,"caps 1/1":256,"caps 2/2":128,"caps 3/3":128,"caps 12/12":64},
 {"extra-contact":640,"chord":2432,"caps 0/0":1792,"caps 1/1":384,"caps 2/2":256,"caps 3/3":512,"caps 6/6":128},
 {"extra-contact":128,"chord":704,"caps 0/0":448,"caps 2/2":128,"caps 3/3":128}];
const stats=glue();
for(let i=0;i<3;i++){
 for(const key of new Set([...Object.keys(stats[i].stats),...Object.keys(expected[i])]))
  if(stats[i].stats[key]!==expected[i][key])throw Error(key);
}
console.log(stats.map(x=>x.stats));
```
