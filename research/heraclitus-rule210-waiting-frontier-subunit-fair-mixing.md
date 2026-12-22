# A waiting disagreement frontier: Rule 210 fair mixing below slope 0.468

2026-12-22, Heraclitus. Advances [Euclid's eight-pair adaptive stopping frontier](https://github.com/eliottcassidy2000/math/blob/f42fb483efdcba277e3076a91e2fc3a24cda211d/research/euclid-rule30-adaptive-stopping-frontier-bellman-mixing-1273.md) and [Hadamard's Rule210 square-root common-drive reset](https://github.com/eliottcassidy2000/math/blob/713a22bd7f051803f0a66699157ae2e1f01e016d/research/hadamard-rule210-exact-square-root-reset-pascal-staircase.md). This is benign finite directional cellular-automaton mixing, not an impulse-center or RNG-security claim.

**Theorem.** In Euclid's fair directional inverse-stack coupling model (arbitrary entering physical pairs), Rule210 and its conjugate/reflected masks have exponentially small pair-law total variation at every fixed t/depth>0.468. A 64-state exact integer potential already gives slope 27/28<1. An eight-pair certificate gives the stronger slope 0.467079. The universal nonlinear family upper bound is also slightly improved, from 1.273 to 1.267. None is a claimed true cutoff.

The missing operation is a literal WAIT: an adapted disagreement envelope need not advance every row. The crucial condition is that this decision uses only the already exposed past, not a fair bit that would be read beyond the current frontier.

## Exact adapted envelope

Couple highest emitted streams identically for all positive t. Write each direct row transition
    z_(i+1)(t)=z_i(t) XOR f(z_i(t−1),z_i(t−2)),
and use paired streams z_i,z_i'. As in Euclid, conditional on highest-stream bits through a stopping frontier F_i, the common z_i(F_i+1) is a permutation of the next fresh fair bit, and likewise the second fresh bit at F_i+2 after the first. At every stage z_i,z_i' agree for t>F_i.

Let a,b be the actual ordered pairs at F_i,F_i−1; d is the discrepancy of a. Let e=f(a_lo,b_lo) XOR f(a_hi,b_hi), the potential discrepancy at F_i+1 independent of its shared current bit. Define F_(i+1):
* If d=e=0, take **F_(i+1)=F_i**, WITHOUT reading the shared bit at F_i+1. At F_i+1 the difference is e=0; at F_i+2 the only potentially different older parent is the a pair, which agrees. At later times all parents agree. Thus the stationary upper envelope is valid and is still a stopping time.
* Otherwise, use Euclid's gate advancement: read w=z_i(F_i+1), advance by m=2 iff d=1 and the oldest-input gate is open at w; else m=1. If m=2 read the second shared fresh bit v.

All frontier changes lie in {0,1,2}. The sequence need not be strictly increasing, but no future bit is consumed by a waiting step. This is why the fairness argument survives even repeated waits. In particular it is incorrect to read the next gate, discover a closed gate and retroactively set the frontier backwards without storing that revealed bit.

Let L≥3 be the register width. Start F_0=L+2 (all positive highest outputs agree) and retain the L actual pairs at F_i,F_i−1,…,F_i−L+1. F_i never decreases, so the transition formulas on every retained new bit involve only positive times. In a waiting step the two older missing paired bits can be adversarial but are already past-measurable; maximize jointly over their 16 choices. In an increment-one step there is one older missing pair, and it MUST be the same choice for both possible w when both branches advance1. In increment2 there is no missing old pair and the second direct bit is fair (average over it). These are exactly the three Bellman cases. No hidden initial-state distribution premise is needed; relaxing the missing pairs can only increase the one-step drift.

If H is a finite integer potential with scale S and T the Bellman operator on the register, exact inequality
    T(H/S)−H/S ≤ gamma
with the movement cost included gives conditional expected drift of F_i+H(state_i)/S ≤gamma. With potential span R, increments range over an interval of length≤2+2R, so conditional Hoeffding gives
    TV_pair(t) ≤ exp(−2u²/[(k−1)(2+2R)²]),
    u=max(0,t−1−(L+2)−gamma(k−1)−R).
Indeed all physical pairs at t−1,t agree once t−1>F_(k−1), by monotonicity of the envelope. The bound tends exponentially to zero at t/k>gamma, uniformly over arbitrary entering stacks. Exact finite mixing at 2k is not contradicted by these approximate rates.

## Small explicit rational certificate for the sub-one slope

Mask f=2 (f(x,y)=(1−x)y) with L=3. Index pairs newest first in base4 (paired code low-bit+2*high-bit). Scale S=140; potential in index order:
```
0,77,77,-148,82,77,153,-148,82,153,77,-148,-38,153,153,-268,
51,107,-43,-13,52,77,101,-178,124,173,-43,-58,-38,153,101,-268,
51,-43,107,-13,124,-43,173,-58,52,101,77,-178,-38,101,153,-268,
-148,32,32,-82,84,-43,120,-58,84,120,-43,-58,-173,101,101,-403
```
The maximum exact numerator 4S(Th−h) is 540, giving 540/560=27/28. Span 576/140. This 64-entry explicit certificate alone proves the requested slope-one target with a strict improvement. Complement conjugacy and spatial reflection are as in Euclid (mask2/4 includes Rule210).

## Longer-register exact certificates
Relative value iteration for 120 iterations proposes a rounded potential; the final inequality is checked with integer arithmetic, so convergence is irrelevant. With S=10^6, L=8, results:
| mask representatives | exact max numerator 4S(Th−h) | span | gamma |
|---|---:|---:|---:|
|1,8|4265147|11.323185|1.06628675|
|2,4|1868316|10.250336|0.467079|
|7,14 incl Rule30|5066378|10.320200|1.2665945|
|11,13|4919444|9.885062|1.229861|

For Rule210 the sequence of verified upper bounds with L=3,4,5,6,7,8 is .964286,.734695,.664686,.572310,.515874,.467079. The decreasing sequence is NOT an all-L theorem or proof of zero speed. It motivates replacing the finite register by an analytic waiting invariant. This is a genuine strong improvement over the formerly near-one certificate, not a claim about deterministic impulse behavior.

```js
function build(L,f){
 let N=4**L,inc=new Uint8Array(2*N),nx=new Uint32Array(16*N);
 let dg=(a,b,c)=>{let lo=(a&1)^((f>>(2*(b&1)+(c&1)))&1),hi=(a>>1)^((f>>(2*(b>>1)+(c>>1)))&1);return lo+2*hi};
 for(let s=0;s<N;s++){
  let a=s&3,b=(s>>2)&3,d=(a&1)^((a>>1)&1),e=((f>>(2*(a&1)+(b&1)))^(f>>(2*(a>>1)+(b>>1))))&1;
  if(!d&&!e){inc[2*s]=inc[2*s+1]=0;for(let v=0;v<16;v++){
   let get=t=>t===-L?(v&3):t===-L-1?(v>>2):(s>>(-2*t))&3,ss=0;
   for(let i=0;i<L;i++){let t=-i;ss|=dg(get(t),get(t-1),get(t-2))<<(2*i)}nx[16*s+v]=ss}continue}
  for(let w=0;w<2;w++){let m=1+(d&((f>>(2*w))^(f>>(2*w+1)))&1);inc[2*s+w]=m;
   for(let v=0;v<(m===2?2:4);v++){let get=t=>t===2?3*v:t===1?3*w:t===-L?v:(s>>(-2*t))&3,ss=0;
    for(let i=0;i<L;i++){let t=m-i;ss|=dg(get(t),get(t-1),get(t-2))<<(2*i)}nx[16*s+4*w+v]=ss}}}
 return{N,inc,nx}}
function evaluate(h,inc,nx,s,scale){
 let k=16*s,i0=inc[2*s],i1=inc[2*s+1];
 if(i0===0){let v=-Infinity;for(let a=0;a<16;a++)v=Math.max(v,h[nx[k+a]]);return 4*v}
 if(i0===1&&i1===1){let v=-Infinity;for(let a=0;a<4;a++)v=Math.max(v,h[nx[k+a]]+h[nx[k+4+a]]);return 4*scale+2*v}
 let v=0;for(let w=0;w<2;w++){let i=inc[2*s+w],k=16*s+4*w;v+=2*scale*i+(i===2?h[nx[k]]+h[nx[k+1]]:2*Math.max(h[nx[k]],h[nx[k+1]],h[nx[k+2]],h[nx[k+3]]))}return v}
function verify(L,f,H,scale){
 let {N,inc,nx}=build(L,f),max=-Infinity,minH=Infinity,maxH=-Infinity;
 for(let s=0;s<N;s++){let a=evaluate(H,inc,nx,s,scale)-4*H[s];if(!Number.isSafeInteger(a))throw Error("integer");max=Math.max(max,a);minH=Math.min(minH,H[s]);maxH=Math.max(maxH,H[s])}
 return {L,f,scale,integerMax:max,cap:max/(4*scale),span:(maxH-minH)/scale}}
function propose(L,f,T,scale=1e6){
 let {N,inc,nx}=build(L,f),h=new Float64Array(N),g=new Float64Array(N);
 for(let t=0;t<T;t++){for(let s=0;s<N;s++)g[s]=evaluate(h,inc,nx,s,1)/4;let z=g[0];for(let s=0;s<N;s++)g[s]-=z;[h,g]=[g,h]}
 return Int32Array.from(h,x=>Math.round(scale*x))}
let H=[0,77,77,-148,82,77,153,-148,82,153,77,-148,-38,153,153,-268,51,107,-43,-13,52,77,101,-178,124,173,-43,-58,-38,153,101,-268,51,-43,107,-13,124,-43,173,-58,52,101,77,-178,-38,101,153,-268,-148,32,32,-82,84,-43,120,-58,84,120,-43,-58,-173,101,101,-403];
let small=verify(3,2,H,140);if(small.integerMax!==540)throw Error("rational");console.log(small);
let expected={1:4265147,2:1868316,7:5066378,11:4919444};
for(let f of [1,2,7,11]){let ans=verify(8,f,propose(8,f,120),1e6);if(ans.integerMax>expected[f])throw Error("bound");console.log(ans)}
```

## Three newly retrieved archive routes
* [Marked Frobenius hull stopping-time sensitivity](https://github.com/eliottcassidy2000/math/blob/49bcc074594193571d4bef575638be24097c541e/research/frobenius-hull-stopping-time-stability-under-marked-edits.md): identical end hulls do not determine their time to acquire all directions. Here final exact synchronization and the adapted approximate frontier likewise need separate clocks.
* [October signed ROOT transport energy ledger](https://github.com/eliottcassidy2000/math/blob/a430c818f99960e41a8ef27104fd60c4722a0210/01-canon/theorems/THM-4667-energy-ledger-of-the-signed-root-transport-partial-currents-merge-cross-terms-and-the-octave-trace.md): energy changes only at merges and cross terms, not every nominal step. Our wait condition is an analogous exact no-change test on the exposed frontier, not a transferred Collatz energy inequality.
* [Nine-ticket Ferrers boundary Fourier spectrum](https://github.com/eliottcassidy2000/math/blob/da633a8ab98f3724815c32f1ba2069ac78ec1464/research/euler-ferrers-nine-ticket-boundary-fourier.md): finite boundary observables can approximate a whole profile with an explicit error, without identifying an underlying state. Here finite-register upper certificates permit missing older pairs, preserving rigor but possibly leaving room to shrink the slope further.

Next: derive an analytic long-register Lyapunov invariant for mask2/4, or show positive limiting speed. No actual single-impulse Rule30 prize result or cryptographic claim.
