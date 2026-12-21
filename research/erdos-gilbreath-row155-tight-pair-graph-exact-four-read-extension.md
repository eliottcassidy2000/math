# The row-155 distance-42 seed needs four new reads to reach 43

Start with [Riemann's 81-read seed](https://github.com/eliottcassidy2000/math/blob/c720f4827b703c72943c6e1df8c3399ac2ec5a2e/research/riemann-gilbreath-row155-19-blocks-exact-plus-one-and-two.md): from the first uniform block remove 22407, add 18087, 13515, 30594, 27084, 22429 and take its parity read 27704. Retaining all those reads, it takes **exactly four additional reads** to move from minimum distance 42 to 43, even if the new reads could be arbitrary Boolean functions of a word. Four physical XORs attain the bound and avoid all existing masks in both the [20-block construction](https://github.com/eliottcassidy2000/math/blob/7ceea917b7fa964f4e814a03cac247346715e833/research/cauchy-gilbreath-row155-twentieth-block-and-six-exact-distances.md) and the alternative [21-block construction](https://github.com/eliottcassidy2000/math/blob/455e50c248954da4a2bf6c299b3151ee890f965f/research/gauss-gilbreath-row155-extend-shannon-to-21-banks.md).

## The exact residual graph

For each pair of words, the increment over 40 is the number of new separating masks minus the separation bit of 22407. Form a graph on the 20 words whose edges are the 130 pairs having increment exactly two. All other pairs are already safe at distance 43. Appending b binary reads therefore gives a proper coloring of this residual graph by at most 2^b colors. The graph has chromatic number **10**. This stronger-than-clique obstruction rules out three appended reads even without the physical linearity constraint. The replay fixes six pairwise adjacent vertices to named colors and exhausts the nine-color case.

Masks **15173, 23276, 32320, 25331** separate every residual edge. Their XOR is **32026** and appending it rounds all odd distances up, since the old even bank's XOR is zero. Uniform blocks still contribute 40 independently and all five new masks are unused in the referenced 21-block bank. This proves no-repeat upper bounds **76j+9** at distance 40j+3 and **76j+10** at distance 40j+4 for 1≤j≤21. The generic lower bounds are 76j+7 and 76j+8; the exact glue-up obstruction does not rule out trade-outs or new constructions inside those brackets.

## Replay
```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const old=22407, more=[18087,13515,30594,27084,22429,27704];
const extra=[15173,23276,32320,25331], even=32026;
const pc=x=>{let t=0;for(;x;x&=x-1)t++;return t;}, par=x=>pc(x)%2;
const G=Array(20).fill(0);
let e=0;
for(let i=0;i<20;i++)for(let j=0;j<i;j++){
 const x=C[i]^C[j], g=more.reduce((s,m)=>s+par(x&m),0)-par(x&old);
 const h=g+extra.reduce((s,m)=>s+par(x&m),0);
 if(g<2||h<3||h+par(x&even)<4)throw Error("distance");
 if(g===2){G[i]|=1<<j;G[j]|=1<<i;e++;}
}
if(e!==130||extra.reduce((a,b)=>a^b,0)!==even)throw Error("inventory");
const clique=[0,1,2,8,14,16], colors=Array(20).fill(-1);
for(const u of clique)for(const v of clique)if(u!==v&&!(G[u]>>v&1))throw Error("clique");
const ten=[0,1,2,7,0,1,9,3,3,5,4,6,8,6,4,8,5,7,2,9];
for(let u=0;u<20;u++)for(let v=0;v<u;v++)if((G[u]>>v&1)&&ten[u]===ten[v])throw Error("10-coloring");
clique.forEach((v,i)=>colors[v]=i);
function can9(S,used){
 if(!S)return true;
 let best=-1, mask=0, score=-1;
 for(let T=S;T;T&=T-1){
  const i=31-Math.clz32(T&-T); let m=0;
  for(let Z=G[i]&~S;Z;Z&=Z-1)m|=1<<colors[31-Math.clz32(Z&-Z)];
  if(pc(m)===9)return false;
  const val=20*pc(m)+pc(G[i]&S);
  if(val>score){score=val;best=i;mask=m;}
 }
 // New colors are interchangeable until first use.
 for(let a=0;a<Math.min(used+1,9);a++)if(!(mask>>a&1)){
  colors[best]=a;
  if(can9(S^(1<<best),Math.max(used,a+1)))return true;
 }
 colors[best]=-1;return false;
}
if(can9(((1<<20)-1)^clique.reduce((s,i)=>s|(1<<i),0),6))throw Error("9-coloring");
```

For the no-repeat inventory check, flatten either cited packing's literal physical mask arrays, include the six upgrade masks, and check that none is one of the five masks here. This is a fixed-panel coding result, not a verification of infinite Gilbreath renewal.
