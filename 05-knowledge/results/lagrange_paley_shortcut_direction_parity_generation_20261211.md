# Six-bit Paley shortcuts generate precisely the direction-even subspace

2026-12-11 · Lagrange

Take the orbit-restricted Paley tiling cube on the additive space V=F_(7^f), f odd and ≥3. In characteristic seven its coordinates are the affine F_7-lines: each line has two Fano tilings and one direction (its one-dimensional F_7-subspace). Use only the six-coordinate jumps from [Hardy's affine template](hardy_paley_characteristic7_minimal_trade_six_flip_shortcut_20261211.md), each realized as two ambient primitive trades. Allow the two trade volumes to vary, rather than imposing the [simultaneous cap 24](hardy_paley_two_move_shortcut_optimal_volume_cap_20261211.md).

**Two cube vertices are joined by a chain of these jumps exactly when their XOR has even parity separately in every direction.** Thus the shortcut-only graph has

```
number of directions  d = (7^f−1)/6,
number of line bits   N = d·7^(f−1),
components             2^d, each of size 2^(N−d).
```

For f=3 the rank is **2736 out of 2793**, with 57 independent parity checks. The assertion is about the macrograph of this one six-bit template, not the full primitive-trade graph (which already permits one-bit cube edges).

## From the template to local line pairs

For each valid t from Hardy's construction the support consists of two distinct affine lines in each of three distinct directions in the plane P=span_F7(1,t). The line pairs are in directions 1, t+2 and 3t+4. All translations of such a support are legal. All square dilations are also legal because they preserve Paley arcs. The two-step realization works at **any** cube vertex: keep the mixed intermediate that occupies six triangles of the prescribed vacancy side per affected block, and use the chosen cube vertex and its support-complement as the endpoints. On a vacancy-side block the affected triangle touches the mixed switch directly; on the opposite side it attaches through a connected Fano overlap with one vertex deleted. Thus both moves stay primitive, and each replaces at most 42 triangles. If the endpoint agrees on exactly three vacancy sides, both moves replace exactly 24.

Fix one template in a plane and use translations only within that plane. Choose coordinates x,y on it so that the projections to the transverse cosets of two of its directions are x and y, and to the remaining direction they are x+y. This is possible because the three directions are distinct; scale the two independent linear forms by the two nonzero coefficients of the third. Each translated six-bit vector is described by the three projected differences of pairs of parallel lines. Consequently summing selected translated vectors over F_2 is equivalent to taking the three projected parity vectors of the translation set, and convolving each with the template pair in its direction.

To produce **only the original pair in the x+y direction**, use these six translations in the normalized coordinates:
```
(0,6), (0,2), (1,2), (1,3), (2,3), (2,6).
```
Every x and y fiber is hit evenly, while the x+y values are exactly the six nonzero classes. Convolution of that vector with any pair = convolution of the delta at zero with the pair, because convolving the full constant vector with a pair vanishes in characteristic two. Therefore all other bits cancel. Translation gives any positioning of the pair; scalar dilations by 1,2,4 and reversing the order of the two lines allow every nonzero transverse separation, since ±{1,2,4}=F_7^*. Those dilations preserve this plane and Paley orientation.

The six-translation number is optimal **within translates of this fixed template in this plane** for reproducing just its original pair in one direction. In each transverse 7-cycle, convolution with the fixed pair has kernel exactly the constant vectors. To get zero in the other two directions an odd-size translation set would need to hit all seven transverse classes oddly, so needs at least seven. An even-size set must use the even preimage of the desired pair in the target direction, namely the six-class complement of the delta. Thus it needs at least six. This is not a lower bound when different affine templates may be mixed.

## Global reachability

Necessity of even parity is immediate: each jump has two lines in each occupied direction. For sufficiency fix any direction D and a square generator a of D. There are (7^f−7)/4 valid parameters t outside F_7 in the template. Since this exceeds the size 7^(f−1) of a hyperplane, their images span V/F_7. Select f−1 valid parameters t_i forming a basis modulo F_7. The square dilate a of the template for t_i has a pair in direction D in the plane span_F7(a,a t_i).

For any two affine lines of direction D, express their displacement modulo D in this basis. Connect the lines by a chain of at most f−1 steps, each inside a translate of one of the selected planes. Every step's two-line flip is a sum of six template jumps by the local construction. The internal line flips cancel. Pair all the changed lines separately in their own directions; this produces the desired even vector. For an XOR of Hamming weight h, the construction uses at most 3(f−1) template jumps per changed line, i.e. 3(f−1)h jumps in total, each of which is two primitive trades.

Equivalently, over F_8 the translation representation diagonalizes into characters indexed by linear forms ℓ:V→F_7. The line module in direction D contributes one dimension at ℓ precisely when ℓ kills D. At a nonzero ℓ, choose a template plane through D not contained in ker ℓ. Exactly one direction in that plane is killed by ℓ, so the template's Fourier projection isolates D, and its two line phases differ. Hence every nontrivial direction character is generated; only the constant character in each direction is missing. The six-translation certificate makes this spectral argument constructive without extending scalars.

A distinction at cap 24: for this specific template the vacancy pattern has one of each orientation in each occupied direction. An exactly balanced move matches it on three of the six positions, forcing the current six-bit restriction to have even Hamming weight. Such a move changes total Hamming weight by 2 modulo 4, so the cap-24 template graph is bipartite within each total-parity sector. The connectivity theorem above does not imply cap-24 connectivity.

## Exact rank replay in F_343

The code spans the 39,102 vectors obtained using just two parameters modulo F_7, all 57 square direction representatives, and all 343 translations. It checks rank 2736 directly.

```js
const q=343,mod=x=>(x%7+7)%7;
const v=n=>[n%7,Math.floor(n/7)%7,Math.floor(n/49)];
const pack=w=>w[0]+7*w[1]+49*w[2];
const add=(a,b)=>pack(v(a).map((x,i)=>mod(x+v(b)[i])));
const mul=(a,b)=>{const x=v(a),y=v(b),w=[0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[(i+j)%3]+=x[i]*y[j]*(i+j>=3?2:1);return pack(w.map(mod))};
const sub=(a,b)=>add(a,mul(6,b)),sq=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
const U=[[0,1,2],[0,4,3],[0,5,6],[1,3,7],[2,7,5],[4,6,7]],V=[[0,0],[1,0],[5,0],[3,5],[2,1],[4,3],[6,1],[0,1]];
const dir=a=>Math.min(a,mul(2,a),mul(4,a)), dirs=[...new Set([...sq].map(dir))].sort((a,b)=>a-b);
const cand=Array.from({length:q-7},(_,i)=>i+7).filter(t=>sq.has(add(t,2))&&sq.has(add(mul(3,t),4)));
const ts=[cand[0],cand.find(t=>mod(v(t)[1]*v(cand[0])[2]-v(t)[2]*v(cand[0])[1]))];
const lines=new Map(),bits=[];
const key=(a,x)=>dir(x)+","+Math.min(...Array.from({length:7},(_,k)=>add(a,mul(k,x))));
for(const a of dirs)for(let b=0;b<q;b++){const k=key(b,a);if(!lines.has(k)){lines.set(k,lines.size);bits.push(1n<<BigInt(bits.length))}}
let rank=0,ng=0;const B=[], of=(a,x)=>bits[lines.get(key(a,x))];
for(const t of ts){
 const W=V.map(([a,b])=>add(a,mul(b,t)));
 const arcs=U.map(([i,j])=>[W[i],sub(W[j],W[i])]);
 for(const a of dirs)for(let b=0;b<q;b++){
  let r=0n;const count={}; for(const [w,h] of arcs){const x=mul(a,h);r^=of(add(b,mul(a,w)),x);const k=dir(x);count[k]=(count[k]??0)+1;}
  if(Object.values(count).sort().join()!=="2,2,2")throw Error("direction bank");
  ng++;
  while(r){const ix=r.toString(2).length-1;if(!B[ix]){B[ix]=r;rank++;break}r^=B[ix]}
 }
}
if(rank!==2736||lines.size!==2793||dirs.length!==57||cand.length!==84)throw Error(JSON.stringify({rank,ng,lines:lines.size,dirs:dirs.length,ts}));
return {rank,ng,lines:lines.size,directions:dirs.length,ts,valid:cand.length};
```
