# An adaptive block schedule lowers the Rule 30 prefix bound to 0.378636

2026-12-11. Builds on [Littlewood's prefix model](https://github.com/eliottcassidy2000/math/commit/8ad27ebbbe4abb46274a1441df54629403221a6d) and the [fixed-block matrix-free certificate](euclid_rule30_matrix_free_prefix_shield_below_two_fifths_20261211.md). Using different certified block lengths according to the known suffix gives a bound of 0.39 with lengths 5 to 8, and at most **0.378636** with lengths 8 to 12, strictly below the previous fixed-length upper bound 0.396641. The result holds against all modifications of the right suffix of a fixed fair input cut, not just a random modification. It says nothing about the single-seed center column or the exact best speed.

## Controlled suffix chain

Allow q=5,6,7,8, and use a common old suffix width L=2*8−1=15. For each candidate q compute D_q(w), the smallest retreat from the current boundary that certifies a prefix after q steps, with no rightward advance allowed. This uses only the last 2q−1 bits of w, by left permutivity as in the fixed-block proof. The new retained bits have length k'=max(0,L−q−D_q(w)), and form the low k' bits after packed evolution of w. The remaining bits in the next suffix are again fair and independent conditional on the history: their original leftmost pivots lie strictly to the left of the old inspected floor. Choosing q as a function of the full w does not change this fact, because every candidate and the choice are determined at or to the right of that floor.

At a state (k,u), with k already retained bits, the full word w is uniformly distributed over the aligned interval whose top k bits are u. There are 2047 possible states (k<=10). Let alpha=0.39. Use a bounded potential H, and, after revealing w, choose a q minimizing D_q(w)−alpha*q+H(next_q(w)). The checked certificate is that the average of this minimum over each state interval is at most H(k,u). Finite rounding is used only to propose H. The final integer inequalities are explicit. Telescoping then gives expected cumulative retreat at most alpha times cumulative time plus a constant; a bounded martingale argument gives the almost-sure limsup analogue. To hit a prescribed horizon T, continue the policy only while at least eight layers remain, and run the usual one-layer shield for the last at most seven layers. The resulting overhead is bounded independent of T, and expectation telescopes at this bounded stopping time.

## Monotonicity for the query guarantee

The adaptive policy's endpoint need not be monotone in the starting cut. Do not use it directly as an adaptive stopping rule for queries. Instead use the farthest certified endpoint among *all* block schedules whose lengths sum to T, with lengths 1,5,6,7,8. For any fixed schedule its endpoint is monotone in the starting cut, so the maximum is monotone as well. This maximum can also be computed by a dynamic program over elapsed time: for each last block length, apply its nondecreasing certified-boundary map to the best prior boundary. The resulting retreat is never larger than that of the certified policy above, even though that policy chose its schedule from the data. The fixed-cut tail identity for the prefix reader therefore yields expected query cost at most n+1.39T+O(1) for n>=2T. Correctness is zero-error on every input. The limit assertion at a fixed cut uses the same policy or the pointwise-better best schedule; no spatial mixing is assumed.

## Replay

The code uses (D_q) truth-table folding and a shared interval-sum pass for the pointwise minimum. In the last iteration the residuals are exact integers and all are nonpositive. On the 0.39 certificate the *largest* residual divided by the interval size, at the scale 10^6, is −1683.3125 (five potential updates).
```js
function variable(opts,A,rounds=8){
 const qmax=Math.max(...opts),qmin=Math.min(...opts),L=2*qmax-1,K=1<<L,km=L-qmin;
 const B=1<<qmin,nb=K/B,S=(1<<(km+1))-1,scale=1000000;
 const tables=opts.map(q=>{
   const evo=w=>{for(let i=0;i<q;i++)w^=(w>>>1)|(w>>>2);return w;};
   let t=new Uint8Array(1<<(2*q));for(let w=0;w<t.length;w++)t[w]=evo(w<<1)&1;
   let consts=[];
   for(let l=2*q-1;l>=q;l--){const z=new Uint8Array(1<<l);
    for(let w=0;w<z.length;w++)z[w]=t[w]===t[w+z.length]?t[w]:2;
    consts[l]=z;t=z;
   }
   const d=new Uint8Array(K),N=new Uint32Array(K),shift=L-(2*q-1);
   for(let w=0;w<K;w++){
    const v=w>>>shift;let D=0;
    for(let j=1;j<=q;j++)if(consts[2*q-j][v>>>(j-1)]===2){D=q-j+1;break;}
    d[w]=D;const k=Math.max(0,L-q-D);N[w]=(1<<k)-1+(evo(w)&((1<<k)-1));
   }
   return {q,d,N};
 });
 let H=new Int32Array(S),P=new Float64Array(nb+1);
 for(let m=0;m<=rounds;m++){
  const mx=H.reduce((a,b)=>Math.max(a,Math.abs(b)),0);
  if((2*qmax*scale+2*mx)*K>=Number.MAX_SAFE_INTEGER)throw Error("precision");
  P[0]=0;let j=0;
  for(let i=0;i<nb;i++){let b=0;
   for(let n=j+B;j<n;j++){
    let r=1e9;for(const {q,d,N} of tables)r=Math.min(r,d[j]*scale-A*q+H[N[j]]);
    b+=r;
   }
   P[i+1]=P[i]+b;
  }
  const S0=P[nb]/K,J=new Int32Array(S);let worst=-1e9,ok=true;
  for(let k=0;k<=km;k++)for(let u=0;u<(1<<k);u++){
   const a=nb>>k,D=a*B,i=(1<<k)-1+u,R=P[(u+1)*a]-P[u*a]-D*H[i];
   if(R>0)ok=false;worst=Math.max(worst,R/D);
   J[i]=Math.round(R/D+H[i]-S0);
  }
  if(ok||m===rounds)return {opts,A,rounds:m,S,worst,ok};
  H=J;
 }
}
const C=variable([5,6,7,8],390000,12);
if(!C.ok||C.rounds!==5||C.worst!==-1683.3125)throw Error("certificate mismatch");
```

## Improved certificate using lengths 8 through 12

Take qmax=12, qmin=8, L=23, and 65535 states (k<=15). With nominal alpha=0.38, after three potential updates the maximum corrected average is −4192999/256 in units of 10^(−6), i.e. −16378.90234375 at the integer scale. Keep that potential and its policy. Replacing alpha by 0.378636 increases the corrected reward by at most 12*(380000−378636)=16368 in those units, which is smaller than the slack. Hence the all-input suffix certificate has fair-input almost-sure retreat limsup at most 0.378636 and expected monotone-reader query count at most **n+1.378636T+O(1)**. For the reader's best-schedule dynamic program use lengths 1,8,9,10,11,12 instead; the proof is otherwise unchanged.
```js
const C12=variable([8,9,10,11,12],380000,12);
if(!C12.ok||C12.rounds!==3||C12.S!==65535||C12.worst!==-4192999/256)
 throw Error("twelve-layer-bank certificate mismatch");
if(12*(380000-378636)*256>=4192999)throw Error("slack mismatch");
```
