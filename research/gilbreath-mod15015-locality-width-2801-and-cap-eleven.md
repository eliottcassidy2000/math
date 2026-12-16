# The mod-15015 wheel needs 2,801 gaps at cap ten

Extend the [mod-105 and mod-1155 locality calculation](https://github.com/eliottcassidy2000/math/blob/287819396b233b5335ad1e49fd3ccbace5fc6633/research/gilbreath-mod105-mod1155-sharp-wheel-locality.md) to the five-prime wheel (M=3·5·7·11·13=15015). A word of positive half-gaps is legal if one initial address makes every partial sum, including the empty sum, a unit modulo (M). For a given cap the exact locality width is the largest length of a minimally illegal word, if finite.

| Half-gap cap | Exact width | Phase separation | First middle point | Boundary gaps |
|---:|---:|---:|---:|---:|
| 6 | 157 | 2145 | 13708 | 5,5 |
| 7 | 327 | 4620 | 872 | 1,2 |
| 8 | 633 | 3465 | 12388 | 6,6 |
| 9 | 2515 | 2310 | 2788 | 6,6 |
| 10 | 2801 | 1155 | 2956 | 3,3 |
| 11 | Infinite | 2310 | 8 | 4,5 |

The first cap with infinite locality width is **11**, not 8. This is about admissibility on a fixed wheel. It neither estimates prime gaps nor proves the left wall in the actual Gilbreath triangle.

## Why the replay is exhaustive

Write (U=(\mathbb Z/M)^\times). In a minimal failure, the prefix and suffix obtained by dropping one outside gap each have legal addresses. On their common middle these addresses have a nonzero difference (e), or we could attach both ends at one address. Reflect if necessary to take (1≤e<M/2). The lifted middle is a path in (U\cap(U-e)); it cannot cross a cyclic gap larger than the half-gap cap. Skipping a point never makes the path longer than using every point in its interval. Thus the largest count of consecutive short overlap gaps plus two bounds the width. Each row of the table attains that bound by starting at the given residue and taking all the indicated short gaps. The modular tests use one address across each *entire* word: for each prime, mark every visited partial-sum residue, and require at least one unmarked residue.

The minimum, across (e), of the largest cyclic gap is 11, attained (up to sign) only at 2310 and 5460. At (e=2310), start at 8 and take a full cyclic overlap circuit (v), consisting of 5,280 gaps with total 15,015. The replay finds (4v5) minimally illegal. Every (4v^k5) is minimally illegal: an extra copy of (v) returns to the same residue and imposes exactly the same conditions. Smaller caps have finite width by the same bound, including caps below six.

This retains the actual boundary witness rather than just the size of the phase set, as in the [guarded phase-monoid comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/8144e117fc3c2608961d14dc978f547fb43c911d/concepts/guarded-computation/prime-wheel-exact-boundary-monoid-and-streaming-states.md). Three archive distinctions guided the test: the [projected ruler](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/01-canon/theorems/THM-3320-projected-k3-z216-fourth-ruler-prefix-and-affine-multicover-closure.md) uses one common table to compress certificates; the [max-halving parity graph](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/01-canon/theorems/THM-4508-structure-of-optimal-sign-strategies-flip-calculus-and-7n-plus-minus-1-at-level-31.md) gives exact periodic itineraries, analogous to pumping only when displacement closes; the [two-contact Borsuk cutoff](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/borsuk_two_contact_one_sided_cap_sharp_threshold_20261210.md) separates sharpness of a certificate model from the original conjecture.

## Standalone replay (JavaScript)

```js
const P=[3,5,7,11,13],M=15015,S=Uint8Array.from({length:M},(_,i)=>+P.every(p=>i%p)),U=[];for(let i=0;i<M;i++)if(S[i])U.push(i);
function board(e){const f=[];for(const x of U)if(S[(x+e)%M])f.push(x);const g=f.map((x,j)=>j+1<f.length?f[j+1]-x:M+f[0]-x);return [f,g];}
let cut=M,es=[],max=[0,0,0,0,0,0];
for(let e=1;e*2<M;e++){const [f,g]=board(e),z=Math.max(...g);if(z<cut){cut=z;es=[];}if(z===cut)es.push(e);
for(let h=6;h<=10;h++){const j=g.findIndex(v=>v>h);if(j<0)throw Error("cut");let k=0;for(let t=1;t<=g.length;t++){const b=(j+t)%g.length;if(g[b]>h)k=0;else{++k; if(k>(max[h]??0))max[h]=k;}}}}
function test(z){return P.every(p=>{let m=1,r=0;for(let j of z){r=(r+j)%p;m|=1<<r;}return m!==(1<<p)-1;});}
function check(v,a,b){return !test([a,...v,b])&&test([a,...v])&&test([...v,b]);}
function word(f,g,x,k){const j=f.indexOf(x);if(j<0)throw Error("start");return Array.from({length:k},(_,z)=>g[(j+z)%g.length]);}
const data=[[2145,13708,5,5],[4620,872,1,2],[3465,12388,6,6],[2310,2788,6,6]];
function find(H,k,E,full=false){
 for(const e of E){const [f,g]=board(e);for(let j=0;j<g.length;j++){const v=word(f,g,f[j],full?g.length:k);if(v.some(x=>x>H))continue;
 for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)if(check(v,a,b))return [e,f[j],a,b,v.length,v.reduce((x,y)=>x+y,0)];}}
}
for(let h=6;h<=9;h++){const [e,x,a,b]=data[h-6],[f,g]=board(e),v=word(f,g,x,max[h]);if(v.some(z=>z>h)||!check(v,a,b))throw Error("witness "+h);}
const candidates=[];for(let e=1;e*2<M;e++){const [f,g]=board(e);let k=0;const j=g.findIndex(v=>v>10);for(let t=1;t<=g.length;t++){const b=(j+t)%g.length;if(g[b]>10)k=0;else if(++k===max[10]){candidates.push(e);break;}}}
const end=find(10,max[10],candidates),pump=find(11,0,es,true);

if(cut!==11||es.join()!=="2310,5460"||max.slice(6).join()!=="155,325,631,2513,2799"||
   end.join()!=="1155,2956,3,3,2799,7948"||pump.join()!=="2310,8,4,5,5280,15015")
  throw Error("certificate");
```
