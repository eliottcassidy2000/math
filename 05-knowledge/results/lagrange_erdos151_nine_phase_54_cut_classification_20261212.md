# The 54-miss nine-phase cuts are two affine-plane shapes

2026-12-12 · Lagrange

[Shannon's phase thresholds](shannon_erdos151_weighted_vertex_cut_phase_threshold_20261212.md) give the minimum **54** for binary vertex cuts with at most nine additive phases on the twisted 81-vertex board. Here is the equality census: **1,404 labeled cuts**, in **16 affine orbits**, or **eight** if the two colors are identified. Only 30 of the 130 candidate two-dimensional period kernels work. This is a restricted vertex-cut objective, not a new exclusion for the red-edge minimum.

## Exact classification for a fixed kernel

A killed original step direction costs at least 81, so discard any kernel killing one. All four directions occur in the quotient F3², as in Shannon's phase argument. Aggregate the original step weights above each quotient direction. A monochromatic line in the quotient costs nine times its aggregate weight in the physical board. Thus to get 54 it is necessary and sufficient to miss two quotient lines and for both of them to have weight three.

To see the equality shape, the twelve triples of the affine plane partition the edges of K9. A mixed line contributes one monochromatic pair and a constant line contributes three. A split with a vertices in one color therefore has
`[binom(a,2)+binom(9-a,2)-12]/2`
constant lines. The minimum two occurs exactly at a=4 or 5. Then the two lines have one of two shapes:

- **Opposite colors and parallel.** Pick the cheap direction, the third (split) line, the assignment of colors to the constant lines, and one of six nonconstant assignments to the split line. This gives 36t cuts for t weight-three directions.
- **Same color and crossing.** Their union is the entire size-five color class. Pick two distinct cheap directions, one line in each (nine choices), and their color. This gives 18 binom(t,2) cuts.

Every cut counted this way has exactly two constant lines by the pair identity. No size-three or smaller phase space attains 54, so a counted cut has precisely the kernel used to count it.

## Kernel census and affine orbits

The exact enumeration examines all 130 planes in F3⁴. Precisely 24 kernels have one cheap direction and six have two; the remaining 100 either kill a direction or have none cheap. Thus 1,296 cuts are parallel and 108 are crossing. Using the [physical affine group of order 1,296](lagrange_erdos151_ternary_defect_dihedral_orbits_20261212.md), the orbit sizes are:

| Shape | Cheap directions | Affine orbit sizes, with multiplicity |
|---|---:|---|
| Opposite-color parallel | 1 | 72 × 4, 144 × 4 |
| Opposite-color parallel | 2 | 72 × 2, 144 × 2 |
| Same-color crossing | 2 | 18 × 2, 36 × 2 |

A color exchange changes the size-five color into the size-four color, which is impossible under an affine permutation alone. Hence it pairs all 16 orbits. The classification gives complete compression at nine phases, not an equivalence with the vertex-only edge palette at 27 phases.

## Archive numbers

- **864, 54 and 45** appear together in the [August modular mixed-word audit](../../01-canon/theorems/THM-3092-modular-mixed-word-fingerprint-and-septimal-counterfeit-separation.md). The carrier there is exactly the same nine-point affine plane, but the statistics differ: 45 affine involutions and 864 ordered modular markings whose product has order six and whose generated subgroup has order 54. The full affine group on the plane need not preserve the projected weights here.
- The October [Collatz backward sieve](../../01-canon/theorems/THM-4554-backward-sieve-keeps-a-positive-proportion-moran-duality.md) independently uses 54 as the return order of doubling modulo 81. This is a cyclic prime-power clock, unlike the elementary-abelian geometry of this board.
- **1,404** also counts positive fine lift entries in the [July digit-diagonal pullback audit](../../01-canon/theorems/THM-2592-fallback-rail-digit-diagonal-pullback-and-primitive-bockstein.md). There its average of 36 per active slice comes from the histogram 24:7, 36:25, 48:7, not from the 36 parallel cuts per cheap direction here.

## Replay

The census checks all 66,560 quotient masks, compares the shape formula for each kernel, and then builds the physical affine orbits.

```js
const R=n=>Array.from({length:n},(_,i)=>i),V=R(81).map(i=>R(4).map(j=>Math.floor(i/3**j)%3)),mod=x=>(x%3+3)%3;
const add=(x,y,t=1)=>V[x].reduce((q,b,i)=>q+mod(b+t*V[y][i])*3**i,0);
const P=R(81).filter(x=>x&&x<add(x,x)),W=[5,5,3,3,5,5,3,3],S=[1,3,4,9,10,27,30,37],K=new Map();
for(const a of P)for(const b of P)if(a<b){const h=R(3).flatMap(i=>R(3).map(j=>add(add(0,a,i),b,j))).sort((x,y)=>x-y);K.set(h.join(),h);}
const count={}, all=[];let tested=0;
for(const H of K.values()){
 const C=V.map((_,i)=>Math.min(...H.map(j=>add(i,j)))),Q=[...new Set(C)],O=new Map(Q.map((v,i)=>[v,i]));
 const weights=new Map();let killed=0;
 for(let i=0;i<8;i++){const s=C[S[i]], t=C[add(S[i],S[i])];if(!s)killed+=W[i];else{const d=Math.min(s,t);weights.set(d,(weights.get(d)??0)+W[i]);}}
 let t=0;
 if(!killed)t=[...weights.values()].filter(w=>w===3).length;
 count[t]=(count[t]??0)+1;
 const L=[];for(let i=0;i<8;i++)for(const y of Q){const m=[y,C[add(y,S[i])],C[add(y,S[i],2)]].reduce((m,z)=>m|(1<<O.get(z)),0);L.push([m,W[i]]);}
 let c=0;for(let x=0;x<512;x++){let z=0;for(const [m,w] of L)if(!(m&x)||(m&x)===m)z+=w;if(z===18)c++;tested++;}
 if(c!==36*t+9*t*(t-1))throw Error(JSON.stringify({H,t,c}));
 if(t)all.push({H,t,c,L,C,O});
}
console.log({planes:K.size,count,total:all.reduce((s,x)=>s+x.c,0),tested});

const G=[[1,3,9,27],[1,20,8,54],[2,6,18,54],[2,10,4,27],[3,1,60,20],[3,27,8,10],[6,2,30,10],[6,54,4,20],[10,2,74,6],[10,27,18,3],[20,1,37,3],[20,54,9,6],[27,3,74,1],[27,10,60,2],[54,6,37,2],[54,20,30,1]].map(B=>V.map(v=>v.reduce((s,z,i)=>add(s,B[i],z),0)));
const physical=new Map(); const key=(b,j)=>j.reduce((z,i)=>z+String(b[i]),"");
for(const {t,L,C,O} of all)for(let x=0;x<512;x++){
 let z=0;for(const [m,w] of L)if(!(m&x)||(m&x)===m)z+=w;if(z!==18)continue;
 const b=C.map(v=>x>>O.get(v)&1);
 const w=new Set();
 for(let i=0;i<8;i++)for(let j=0;j<81;j++)if(b[j]===b[add(j,S[i])]&&b[j]===b[add(j,S[i],2)])w.add(b[j]);
 physical.set(b.join(""),{b,t,type:w.size===1?"cross":"parallel"});
}
const A=G.flatMap(g=>R(81).map(h=>g.map(x=>add(h,x)))), hist={}, seen=new Set();
for(const [k,{b,t,type}] of physical)if(!seen.has(k)){
 const D=new Set(A.map(j=>key(b,j)));
 for(const h of D){if(!physical.has(h))throw Error("missing orbit");seen.add(h);}
 const q=[t,type,D.size].join(":");hist[q]=(hist[q]??0)+1;
}
const comp={}, seen2=new Set();for(const [k,{b,t,type}] of physical)if(!seen2.has(k)){
 const D=new Set(A.flatMap(j=>[key(b,j),key(b.map(x=>1-x),j)]));
 for(const h of D){if(!physical.has(h))throw Error("missing orbit");seen2.add(h);}
 const q=[t,type,D.size].join(":");comp[q]=(comp[q]??0)+1;
}
console.log({hist,comp,covered:seen.size});
if(K.size!==130||count[1]!==24||count[2]!==6||physical.size!==1404||
 Object.values(hist).reduce((a,b)=>a+b,0)!==16||
 Object.values(comp).reduce((a,b)=>a+b,0)!==8)throw Error("totals");
```
