# 20 disjoint blocks and six exact no-reread distances near 800

Keep all of [Shannon's 19 disjoint blocks](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md) unchanged. A further 76-read balanced block is disjoint from the entire union. Each block is at distance 40 on every pair. Thus the union has **1,520 distinct XOR reads and distance 800**. It also avoids every new read in [Riemann's +1/+2 upgrade](https://github.com/eliottcassidy2000/math/blob/c720f4827b703c72943c6e1df8c3399ac2ec5a2e/research/riemann-gilbreath-row155-19-blocks-exact-plus-one-and-two.md). The new block itself has the zero-XOR triple (8921,22376,30129).

| Minimum distance | Exact reads, with no logical repeats |
|--:|--:|
|797|1516|
|798|1517|
|799|1519|
|800|1520|
|801|1524|
|802|1525|

Puncture the new block for the first three rows, using its triple for offsets −2 and −3. For +1 and +2 use Riemann's unchanged upgrade in the first block. The [pair and parity lower bounds for punctured distances](https://github.com/eliottcassidy2000/math/blob/a85cdee935525096fc4e2d30311119b5bd4cd518/research/weil-gilbreath-row155-fundamental-period-and-punctures.md) and [exact upgraded residue bounds](https://github.com/eliottcassidy2000/math/blob/5616420454f7e910c87bd680283eed4a2a49bbd6/research/hadamard-gilbreath-row155-exact-residue-one-xor-cube-trade.md) prove optimality even with repetitions permitted. In particular 400 lies are correctable with 1524 reads and no rereads. The search minimized the number of named collisions with the previous union using exact four-column trades, then checked the bank independently. The best cited upper bound is [56 blocks](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md); this is not infinite Gilbreath renewal.

Replay with `bank` assigned the [pinned literal JSON](https://github.com/eliottcassidy2000/math/blob/1a7b999999520162c28d797d2e9aaed6dcd95455/research/shannon-gilbreath-row155-19-disjoint-balanced-banks.json).

```js
const T=[18369,23201,7847,18247,32065,29046,31842,6045,19487,20971,13125,30853,3388,9166,15127,14825,4978,7888,6968,7652,26733,19444,29874,21774,10361,18291,7403,20574,27538,20914,25820,17324,11718,9959,13865,30213,19189,16811,22376,6351,1271,3380,9555,13052,5336,20251,12918,25250,14222,24132,28989,23957,24623,30129,32394,23130,10649,1119,12186,27473,26300,15660,19086,11811,11442,30233,6711,2863,28284,2025,12695,22747,28010,15178,27076,8921];
const {coordinateWords:C,blocks}=bank;
const p=x=>{let b=0;for(;x;x&=x-1)b^=1;return b};
const B=blocks.concat([T]);
const used=new Set(B.flat());
if(B.length!==20||B.flat().length!==1520||used.size!==1520)throw Error("packing");
const more=[18087,13515,30594,27084,22429], h=27704, old=22407;
if([...more,h].some(x=>used.has(x))||!B[0].includes(old))throw Error("upgrade not disjoint");
const R=B[0].filter(x=>x!==old).concat(more);
if(R.reduce((a,x)=>a^x,0)!==h)throw Error("parity");
const triple=[8921,22376,30129];
if(triple.reduce((a,x)=>a^x,0)||triple.some(x=>!T.includes(x)))throw Error("triple");
for(const L of B){
 if(L.length!==76||L.some(m=>C.reduce((s,x)=>s+p(x&m),0)!==10))throw Error("balance");
 if(L.reduce((a,x)=>a^x,0))throw Error("uniform parity");
}
for(let i=0;i<20;i++)for(let j=0;j<i;j++){
 const w=C[i]^C[j],d=L=>L.reduce((s,m)=>s+p(w&m),0);
 if(B.some(L=>d(L)!==40)||d(R)<41||d(R)+p(w&h)<42)throw Error("distance");
}
```
