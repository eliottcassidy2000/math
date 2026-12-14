# Period-three diagnostics give pointwise-optimal adaptive sign reads at every precision

The [two Lucas-face masks](https://github.com/eliottcassidy2000/abstract-structures/blob/f2432f0004a81272a98943204883b6dfed6fa11a/abstract-concepts/lucas-face-f4-diagnostic-masks.md) can be replaced by a single period-three F4 labelling. This gives an exact adaptive gate reader without restricting depth to dyadic values or truncating the interaction order. Compare the [mod-32 triple obstruction](https://github.com/eliottcassidy2000/math/blob/0c0a80db072f1263c5f7dd006a7d662c1ea96899/research/gilbreath_mod32_irreducible_three_gate_certificate_20261214.md) and the [pure interaction of every order](https://github.com/eliottcassidy2000/math/blob/1bd4a2ef2ec849fe38a08698d3a4d963b50cc695/research/gilbreath_all_order_pure_gate_carries_20261214.md): neither obstruction goes away for an original scalar alone.

## Scope and statement

Fix any depth N≥1. On the full triangular Pascal cone, each gate has unknown sign +1 or −1 and either outgoing step multiplies by that sign (work in the flat gauge; source-side sign changes can be included in the known source vectors). Take modulo 2^b with b≥s+1, and suppose every requested source vector is a multiple of 2^s. The usual full-gap setting has s=1. Include two diagnostic source vectors: at source position i they are 2^s times the two binary coordinates of α^i in F4, where α is neither 0 nor 1.

For any fixed unknown board, let P_g be the signed integer path sum from the apex to g, *before* multiplying by g's own sign. There is **one adaptive rule** that reads exactly the gates with `v₂(P_g)<b−s−1` on each board. Their number is both the exact certificate size and the least number of queries any correct individual-sign algorithm can use on that board. Further source vectors can be returned without changing this optimum provided their entries are divisible by 2^s. A gate's two-adic decision now uses signed prefix cancellation, not only the flat binomial coefficient.

## Why two periodic masks suffice

Before multiplying by the sign of g=(a,j), write its suffix vector as the sum of paths from g to the sources (excluding the sign at g). Reducing the two diagnostics after division by 2^s modulo two, every sign becomes 1, so their joint F4 suffix is

    Σ_i binom(N−a,i−j) α^i = α^j (1+α)^(N−a) ≠ 0.

The period-three labels therefore illuminate *every* gate, not just odd-prefix gates on a dyadic face. A single binary source cannot have nonzero mod-two suffix at every gate for N≥2: the last comparison layer forces adjacent source bits to differ, and the previous layer has a suffix `x_j+x_(j+2)=0`. The XOR of the two channels is a third diagnostic; after any one channel erasure the surviving two still illuminate every gate. These are statements about uniform suffix visibility, not lower bounds on the number of channels on one particular signed board.

## Adaptive optimality

Changing the sign at g alone changes each diagnostic by ±2 times P_g times its signed sourced suffix (including the scalar 2^s). At least one diagnostic suffix after normalization is odd, so any correct path on the given board must read g whenever its prefix fails divisibility by `2^(b−s−1)`: its alternative one-flip completion is still permitted and has a different output. This also proves certificate necessity.

Now propagate from the apex, keeping all prefix weights modulo `R=2^(b−s)`. At g the current P_g residue is available before querying g. If divisible by R/2, then multiplying by +1 or −1 is the same mod R: skip it and propagate with either sign. Otherwise read and propagate the actual sign. Induction gives the true prefix weights modulo R on every layer, irrespective of all skipped signs, hence the actual signed output for every requested source at precision 2^b. This proves the simultaneous sufficiency and makes the lower bound pointwise sharp. Board-independent worst-case optimization and the scalar task without diagnostics are different questions.

For example at depth 15 there are 120 gates. At mod 16 with s=1 the all-flat board uses 92 reads, while a replayed signed board uses 93. At mod 32 the counts in the included (separate) sample are 111 and 102. When only the first sign-sensitive bit is requested, the read set depends just on prefix parity and is the usual Lucas support.

The diagnostic vectors are synthetic source markings evaluated with the same comparison tape. They are not freely realizable prime-gap rows, nor does the reader reconstruct a prime's unknown comparisons from their congruence colors. The actual-prime [lower-chart Rule 90 lift](https://github.com/eliottcassidy2000/math/blob/28f3cdab15225905425736ff6e77d33400274c77/research/gilbreath_rule90_high_bit_over_fixed_lower_chart_20261214.md) uses a different input, the situated residue chart, and preserves the original source. Here the gain is an exact finite diagnostic design, not a height bound or a global Frobenius descent.

## Replay

The two diagnostics are encoded by the period [1,2,3] in the basis (1,α). Across 360 deterministic boards, check that the adaptive algorithm returns the full transported prefix row and compare the predicted essential gates to 34,410 explicit one-gate flips.

```js
function run(N,b,s,boards,ask){
 const R=2**(b-s),D=R/2,mod=x=>(x%R+R)%R,diagn=[1,2,3],seen=[];
 let w=[1];
 for(let a=0;a<N;a++){
  const next=Array(a+2).fill(0);
  for(let j=0;j<=a;j++){
   const take=w[j]%D!==0,bit=!ask||take?boards[a][j]:0;
   if(take)seen.push([a,j]);
   const t=bit?-w[j]:w[j];next[j]+=t;next[j+1]+=t;
  }
  w=next.map(mod);
 }
 const val=[0,1].map(k=>mod(w.reduce((z,c,i)=>z+c*((diagn[i%3]>>k)&1),0)));
 return {w,val,seen};
}
let cases=0,checks=0,state=8315;
function rand(){state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>17)&1;}
for(let x=0;x<360;x++){
 const N=2+x%21,b=2+(x%9),s=x%2,signs=Array.from({length:N},(_,a)=>Array.from({length:a+1},rand));
 const t=run(N,b,s,signs,false),a=run(N,b,s,signs,true),hit=new Set(a.seen.map(([k,j])=>k*N+j));
 if(String(t.w)!==String(a.w))throw Error("propagation");
 for(let i=0;i<N;i++)for(let j=0;j<=i;j++){
  signs[i][j]^=1;const u=run(N,b,s,signs,false);signs[i][j]^=1;
  if((String(u.val)!==String(t.val))!==hit.has(i*N+j))throw Error("essentiality");
  checks++;
 }
 cases++;
}
const N=15;
for(const b of [3,4,5,6,7]){
 const a=run(N,b,1,Array.from({length:N},(_,i)=>Array(i+1).fill(0)),true);
 const d=run(N,b,1,Array.from({length:N},(_,i)=>Array.from({length:i+1},rand)),true);
 console.log([b,a.seen.length,d.seen.length,N*(N+1)/2]);
}
console.log({cases,checks});
```
