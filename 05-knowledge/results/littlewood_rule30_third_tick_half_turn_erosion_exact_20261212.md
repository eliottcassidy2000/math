# Rule 30: exact first, second and third half-turn losses

2026-12-12 · Littlewood

At width 2p call an input a **first half-turn loss at tick h** if F^h of the input is invariant under shifting p sites, but F^(h−1) is not. Let S_p be the power sum of the three roots of λ³−λ²−2, so S_1,S_2,S_3=1,1,7. The exact counts of labeled inputs are
```
tick 1: S_p − 1
tick 2: S_p − 1
tick 3: S_p − 1 − 8 · 1_(p ≡ 4 mod 8).
```
The entire third-tick deficit is the single primitive output necklace [0011]: its four rotations each have two width-eight phase parents, and they lift to width 2p for odd p/4. All other first-tick phase parents have a unique same-width ancestor two steps back. This is a spatial-period statement on cyclic rows, not on the single-seed cone.

The result combines [Euler's synchronous half-turn erosion](https://github.com/eliottcassidy2000/math/commit/f968cd3ae20dcb7cbf492c3c98df14d4fc8092de), [Euclid's unique settling inverse](https://github.com/eliottcassidy2000/math/commit/a6e445930e03604812227e3cddc254715500b3fe), and [Riemann's unique pair of fast doublings](https://github.com/eliottcassidy2000/math/commit/6c2dad6505937f17d954ce5bee31d514ee4d1f7c) with an exact **twisted** transfer calculation. The twist reads spatial period drop, whereas the [untwisted two-step trace](https://github.com/eliottcassidy2000/math/commit/b06342257681e89ec96724ce043df00014b8bb19) reads arbitrary collisions between different rows.

## A twisted closed walk reads one 2p-word

Use combined symbols (a_i,b_i) on p sites, but when crossing the cut exchange the two lanes. This identifies them as the two halves of a single periodic 2p-word. For a fixed h, form the graph of windows of 2h combined symbols. Its shifts are allowed if the two neighborhoods of size 2h+1 agree at the center after h Rule 30 steps. Let M be its adjacency and J the lane swap. Then tr(M^p J) counts the words invariant under the half-turn after h. A path from x to Jx lies in a strongly connected component: append its swapped path to return to x. Conversely a twisted path determines a unique labeled 2p-word. This works even for p shorter than the state window, by continuing the word with its swap as often as necessary.

At h=1, the signed tiling classification gives S_p−1 directly: (S_p−1)/2 mixed p-rows have a swapped inverse pair, and there are two phase parents for each. Constant outputs never cause a half-turn loss: all-zero parents are constant, and all-one parents of a 2p-ring have period three, which must then divide p. The unique settling inverse after a forced double lifts each phase parent uniquely and preserves its doubled period, proving the same count at h=2.

## At tick three the shared factors cancel except for one clock

At h=3 the 4,096-state graph has recurrent components of sizes 64,68,214,664. Restricting its edges to those that already agree after two ticks gives exactly the same first three recurrent components with the same internal edges, and removes the last component. The 664-state component is therefore the proper third-collision part for the twisted trace. The swap on it acts without fixed states. Split the adjacency into its +1 and −1 sectors under J, each of dimension 332, with determinants D_+(z)=det(I−zM_+) and D_−(z)=det(I−zM_−). This can be computed directly on one representative per swap pair: in the even sector both lanes contribute +1, in the odd sector a transition to the swapped representative contributes −1.

The exact determinant ratio is
```
D_+(z) / D_−(z) = (1−z−2z³)/(1−z) · (1+z⁴)/(1−z⁴).
```
The replay computes integer traces, uses Newton identities in both sectors, and checks this identity by polynomial cross multiplication. The minus log derivative −z(d/dz)log(D_+/D_−) counts the twisted walks. The first factor gives S_p−1, and the second contributes `−8z⁴/(1−z⁸)`. This proves the exact third-tick count without fitting a recurrence from small rings.

## Consequences at individual period drops

Each first-tick loss has one immediate same-width precursor by the reset rule. If this precursor has no further same-width parent, its next inverse step must double again: mixed rows always have at least a fixed point or a swapped pair in their primitive return. Riemann's fast-double theorem allows this only for [0011], and that return indeed requires width sixteen after the intervening width-eight step. At fixed width 2p it is blocked exactly when p is an odd multiple of four and the actual output is a repetition of one of those four rotations. Hence these are exactly eight lost phase parents in those widths. The total count shows no compensation from any multiple-parent fork: every other first-tick loss has precisely one same-width lift two steps back.

If one wants **primitive input period 2p and primitive output period p**, take odd-divisor Möbius inversion of each count. Indeed a first half-turn loss with smaller mixed output period d|p has preloss period 2d, with p/d odd (otherwise it would already be fixed by the half-turn). Earlier periods can only be doubled versions of that period, but none divides 2p when p/d is odd. Three-to-one period loss goes to a constant and cannot occur in such a mixed ancestry. Thus at the primitive level the entire difference between ticks one and three is exactly eight at p=4 and zero elsewhere.

Equivalently the output distribution, not just its total, is the same at the first three ticks except for that one necklace. For example let B_p(x) be the zero-count polynomial of missing **mixed** p-words from the signed-tiling theorem. Weight each first-loss input by x to the number of zeros in the p-cell representative of its final output. The weighted totals at ticks one and two are 2B_p(x), and at tick three the total is
```
2B_p(x) − 8 x^(p/2) · 1_(p ≡ 4 mod 8).
```
The counting weights are attached to the target output; the Hamming distances of the earlier input pairs need not be preserved by the unique inverse lifts.

The same transfer construction has a multiblock version. For fixed r and h, use r binary lanes and require their F^h center outputs all to agree. At the cut cyclically rotate the r lanes. The trace with that permutation counts labeled width-rp inputs having output invariant under a shift by p, without treating the r lanes as independently periodic. Grouping the twisted trace by the r-th-root eigenspaces of the lane rotation is an exact finite analogue of a Frobenius trace. It retains the cyclic return condition that the ordinary collision adjacency forgets; it does not identify nonlinear Rule 30 with the [additive Frobenius charts](https://github.com/eliottcassidy2000/math/commit/1d1375c4f26e45465b4dbc6a532be5257aa3b08f).

## Standalone exact replay

This computation uses the full 332 terms of Newton's identities for each swap sector; it is not a search through only the small widths.
```js
const f=(a,b,c)=>a^(b|c);
function F(w,t){for(let j=0;j<t;j++)w=Array.from({length:w.length-2},(_,i)=>f(w[i],w[i+1],w[i+2]));return w[0]}
const N=4096,V=Array.from({length:N},(_,i)=>Array.from({length:6},(_,j)=>i>>2*(5-j)&3)), sw=x=>V[x].reduce((p,s)=>4*p+(s===1?2:s===2?1:s),0);
const G=V.map((w,i)=>[0,1,2,3].filter(e=>F([...w,e].map(z=>z>>1),3)===F([...w,e].map(z=>z&1),3)).map(e=>4*(i%1024)+e));
const G2=G.map((r,i)=>r.filter(j=>{const w=[...V[i],j&3].slice(1,6);return F(w.map(z=>z>>1),2)===F(w.map(z=>z&1),2)}));
function recurrent(G){
 const seen=new Set(), stack=[], rev=V.map(()=>[]);
 G.forEach((w,i)=>w.forEach(j=>rev[j].push(i)));
 function forward(i){if(seen.has(i))return;seen.add(i);for(const j of G[i])forward(j);stack.push(i)}
 V.forEach((_,i)=>forward(i));seen.clear();
 function backward(i,K){if(seen.has(i))return;seen.add(i);K.push(i);for(const j of rev[i])backward(j,K)}
 const S=[];for(const i of stack.reverse())if(!seen.has(i)){const K=[];backward(i,K);if(K.length>1||G[i].includes(i))S.push(K)}
 return S.sort((a,b)=>a.length-b.length);
}
const E3=recurrent(G),E2=recurrent(G2);
if(E3.map(K=>K.length).join()!=='64,68,214,664'||E2.map(K=>K.length).join()!=='64,68,214')throw Error('clock components');
for(let i=0;i<3;i++){
 const U=new Set(E2[i]);if(E3[i].some(x=>!U.has(x)||G[x].some(y=>U.has(y)&&!G2[x].includes(y))))throw Error('lower clock mismatch');
}
const K=E3[3], R=K.filter(x=>x<sw(x)),idx=new Map(R.map((x,i)=>[x,i])),n=R.length;
if(n!==332||K.some(x=>!idx.has(Math.min(x,sw(x))))||K.some(x=>x===sw(x)))throw Error('swap');
const result=[];
for(const sign of [1n,-1n]){
 const E=R.map(x=>G[x].flatMap(y=>{const j=idx.get(Math.min(y,sw(y)));return j===undefined?[]:[[j,y<sw(y)?1n:sign]]}));
 let P=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n));
 const tr=[],C=[1n];
 for(let k=1;k<=n;k++){
  const Q=Array.from({length:n},()=>Array(n).fill(0n));
  for(let i=0;i<n;i++){const a=P[i],b=Q[i];for(let j=0;j<n;j++)if(a[j])for(const [v,w] of E[j])b[v]+=a[j]*w;}
  P=Q;tr.push(P.reduce((s,r,i)=>s+r[i],0n));let c=0n;
  for(let j=1;j<=k;j++)c-=C[k-j]*tr[j-1];
  if(c%BigInt(k))throw Error('Newton division');C.push(c/BigInt(k));
 }
 while(C.at(-1)===0n)C.pop();result.push(C)
}
function mul(a,b){const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c}
const [A,B]=result;
if(mul(A,mul([1n,-1n],[1n,0n,0n,0n,-1n])).join()!==mul(B,mul([1n,-1n,0n,-2n],[1n,0n,0n,0n,1n])).join())throw Error('determinant ratio');
console.log('exact half-turn determinant ratio checked');
```
