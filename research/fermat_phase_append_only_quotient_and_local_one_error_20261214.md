# Fermat phase: three distinct added readings are necessary and sufficient at the large prime

Work only with the **ten original large-prime slots**, appended distinct physical slots modulo 274177 and **one possibly wrong reply**. No small-prime answers or residue class are supplied.

* To recover **any nonconstant quotient-only report**, one added slot is necessary and enough. Across all possible single additions the numbers giving 1, 2, or 3 distinguishable quotient components are **273328, 835, 4**. Slot **64878** gives the three components {0}, {1}, and {2,…,15}.
* To recover **all 16 canonical quotients**, exactly **three additions** are needed. A witness is **781, 2082, 3157**.
* To recover **all 64 large-prime phases**, exactly **three additions** are also needed. A witness is **3136, 38450, 45625**.

In contrast, [Euler's unique two-slot XOR extension](https://github.com/eliottcassidy2000/abstract-structures/blob/3ad247e201d3fb95b5e9ccfb8a68be5e6c08d65a/abstract-concepts/fermat-phase-quotient/two-appended-xor-slots.md), with pair 133547 and 135026, does **not** support any nonconstant quotient-only report with one wrong reply. Its strength is noiseless linear parity. The present result allows arbitrary decoding and does not change the full CRT protocol bracket.

## Exact tests

Use the [quotient overlap graph](https://github.com/eliottcassidy2000/math/blob/23555b04cfb5a74f33efdbf75b0d5f56e80d55b5/research/fermat_phase_quotient_xor_and_fixed_error_threshold_20261214.md). Join two quotient values whenever some two representative words have Hamming distance at most two. Exactly the quotient reports constant on each connected component can be decoded. The base graph is connected. Its only vulnerable cross-quotient raw pairs comprise ten at distance one and 75 at distance two.

After one added slot, all ten distance-one pairs remain vulnerable. Delete exactly those distance-two conflicts that split on the new slot, and count components. There are 274,167 possible new slots, including the constant slot but excluding the ten old ones. Slot 64878 produces a directly usable robust three-valued report: take the component of any phase whose 11-read word is within one error of the received word. All such phases yield the same component.

For two added slots to recover the quotient, each must split **every** old distance-one pair. There are 259 eligible slots. Give each its 75-bit failure mask for the old distance-two pairs. An eligible pair works exactly if its masks are disjoint. The census finds no disjoint pair. Three slots are therefore necessary, even for the quotient. The first displayed triple resolves these pairs; the second reaches Hamming distance at least three across all original 64 labels, including pairs in the same quotient.

The same census gives a **five-addition lower bound for correcting two wrong replies** at the large prime, even for just the whole quotient. With any four added slots, every slot must split every old distance-one pair, and each old distance-two pair can be missed by at most one of the four. In particular any two of the four would have disjoint distance-two failure masks, which has already been excluded. This bound concerns the large prime without side information, not [the full CRT repair census](https://github.com/eliottcassidy2000/math/blob/3c4d50e46162fd0b73a6a473263cf53923133023/research/fermat_phase_named_repair_census_and_distance_five_20261214.md), where the small prime supplies some separation.

## Replay

```js



function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");


const literalShort=[[],[[11,50],[14,21],[16,34],[22,59],[23,48],[26,35],[29,34],[30,49],[38,51],[42,53]],[[0,7],[0,35],[0,49],[1,12],[1,35],[2,5],[3,40],[3,45],[3,50],[3,58],[4,17],[4,61],[5,35],[5,63],[6,15],[6,16],[6,53],[7,20],[8,33],[9,18],[9,60],[10,20],[10,31],[10,49],[11,34],[12,47],[13,16],[13,39],[13,47],[14,23],[14,56],[14,59],[16,29],[16,39],[17,27],[17,32],[17,48],[18,37],[18,60],[19,21],[19,30],[19,54],[19,57],[19,62],[20,49],[20,59],[21,27],[21,30],[22,44],[22,61],[23,45],[23,56],[24,43],[25,32],[27,48],[28,51],[28,62],[30,51],[33,36],[33,42],[34,57],[35,40],[36,42],[40,45],[40,58],[40,63],[41,52],[42,44],[43,60],[44,55],[44,61],[46,61],[51,62],[54,57]]];const computed=[[],[],[]];
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if((i>>2)!==(j>>2)){const d=pop(w2[i]^w2[j]);if(d<=2)computed[d].push([i,j]);}
if(JSON.stringify(literalShort)!==JSON.stringify(computed))throw Error("short disagreement table");
{
const E=[[],[[11,50],[14,21],[16,34],[22,59],[23,48],[26,35],[29,34],[30,49],[38,51],[42,53]],[[0,7],[0,35],[0,49],[1,12],[1,35],[2,5],[3,40],[3,45],[3,50],[3,58],[4,17],[4,61],[5,35],[5,63],[6,15],[6,16],[6,53],[7,20],[8,33],[9,18],[9,60],[10,20],[10,31],[10,49],[11,34],[12,47],[13,16],[13,39],[13,47],[14,23],[14,56],[14,59],[16,29],[16,39],[17,27],[17,32],[17,48],[18,37],[18,60],[19,21],[19,30],[19,54],[19,57],[19,62],[20,49],[20,59],[21,27],[21,30],[22,44],[22,61],[23,45],[23,56],[24,43],[25,32],[27,48],[28,51],[28,62],[30,51],[33,36],[33,42],[34,57],[35,40],[36,42],[40,45],[40,58],[40,63],[41,52],[42,44],[43,60],[44,55],[44,61],[46,61],[51,62],[54,57]]], p=274177;
const sq=new Uint8Array(p),cs=[];for(let i=0;i<p;i++)sq[i*i%p]=1;
for(let i=0,c=2**19%p;i<64;i++,c=4*c%p)cs.push(c);
const wb=k=>cs.map(C=>{let x=(2+C*k)%p;return sq[(x*x-2+p)%p];});
const banned=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949]);
function components(x,y=null){
 const d=Array.from({length:16},(_,i)=>i),root=i=>d[i]===i?i:(d[i]=root(d[i]));
 for(const [i,j] of E[1])if(!y||x[i]===x[j]||y[i]===y[j])d[root(i>>2)]=root(j>>2);
 for(const [i,j] of E[2])if(x[i]===x[j]&&(!y||y[i]===y[j]))d[root(i>>2)]=root(j>>2);
 const sets=new Map;for(let i=0;i<16;i++){const x=root(i);if(!sets.has(x))sets.set(x,[]);sets.get(x).push(i);}
 return [...sets.values()];
}
const cand=[], one={}, best1={k:null,sets:[]};
for(let k=0;k<p;k++){
 if(banned.has(k))continue;
 const x=wb(k), cc=components(x);
 one[cc.length]=(one[cc.length]||0)+1;
 if(cc.length>best1.sets.length){best1.k=k;best1.sets=cc;}
 if(E[1].every(([i,j])=>x[i]!==x[j])){
  let mask=0n;for(let i=0;i<E[2].length;i++){const [a,b]=E[2][i];if(x[a]===x[b])mask|=1n<<BigInt(i);}
  cand.push([k,mask]);
 }
}
let good=0,first=null;
for(let i=0;i<cand.length;i++)for(let j=i+1;j<cand.length;j++)if(!(cand[i][1]&cand[j][1])){good++;first??=[cand[i][0],cand[j][0]];}

if(JSON.stringify(one)!=='{"1":273328,"2":835,"3":4}'||best1.k!==64878||
 cand.length!==259||good!==0)throw Error("append census");
if(JSON.stringify(components(wb(133547),wb(135026)))!==JSON.stringify([Array.from({length:16},(_,i)=>i)]))throw Error("old parity pair");
const D0=[781,2082,3157].map(wb),D1=[3136,38450,45625].map(wb);
if(E[1].some(([i,j])=>D0.filter(w=>w[i]!==w[j]).length<2)||E[2].some(([i,j])=>D0.every(w=>w[i]===w[j])))throw Error("quotient witness");

for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){let a=pop(w2[i]^w2[j])+D1.filter(w=>w[i]!==w[j]).length;if(a<3)throw Error("full witness");}}

```

## Three archive draws

* [Golay centroid and Paley seams](https://github.com/eliottcassidy2000/math/blob/faf64dba707e7159ed132d5d4c41b8ad4c17be0f/05-knowledge/results/littlewood_golay_centroid_stabilizer_and_paley_tetrahedral_seams_20261212.md): a quotient cell can be stable even when its full labels are not recoverable. Here connected components are the exact quotient cells after an error.
* [Lonely Runner decorated holonomy groupoid](https://github.com/eliottcassidy2000/math/blob/faf64dba707e7159ed132d5d4c41b8ad4c17be0f/07-reflections/lrc14-the-object-is-a-decorated-obligation-component-holonomy-groupoid-codex-S10.md): compatibility must retain which witness failed. Here a 75-bit named mask, not a failure count, decides whether two additions compose.
* [Negative Collatz shadow](https://github.com/eliottcassidy2000/math/blob/faf64dba707e7159ed132d5d4c41b8ad4c17be0f/05-knowledge/results/collatz_negative_cycle_shadow_20261004.md): one residual witness invalidates all candidate paths obeying a common restriction. Here the shared failure mask invalidates every two-addition repair.
