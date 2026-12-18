# Pair probes recover a common-origin energy: the exact cut-code threshold

This continues the [sharp origin-merging comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e65b129e87611091ad4a0fd2b8e8b3d4bce4e6ae/sources/project-zeros-sharp-common-origin-cost-from-arm-energies.md). Fix the prefix lift and the arm lifts, or take single-atom arms on sufficiently wide affine grids so their marked representatives optimize every tested subunion. This is not a claim about variable lifts or the integral chart in the Lean source.

Write W>0 for prefix mass, a_i>0 for arm mass, V_i for intrinsic arm variance, and x_i=a_i d_i for its signed first moment about the prefix mean. Work with energies after subtracting intrinsic prefix variance. Suppose V_i is known, so the singleton energy determines r_i=|x_i| via
`F_i=V_i+Wx_i²/[a_i(W+a_i)]`.
Drop zero-moment arms from the probe graph, retaining them (and their masses) in the final energy.

Put H_i=V_i+r_i²/a_i. The exact energy of gluing a pair with a shared real origin is
`G_ij=H_i+H_j-(x_i+x_j)²/(W+a_i+a_j)`.
Consequently
`(W+a_i+a_j)(H_i+H_j-G_ij)-r_i²-r_j²=2x_i x_j`.
The two legal reports are separated by `4r_i r_j/(W+a_i+a_j)`; rounding to the nearer legal value tolerates any smaller-than-half separation error on that edge.

Let E be the fixed graph of pair probes on the nonzero arms. The exact worst-case criterion to recover the full common-origin energy with e arbitrary bad pair reports is **edge connectivity at least 2e+1**, taking connectivity zero for a disconnected graph. For zero or one nonzero arm no probes are needed.

**Proof.** After decoding each report to a legal sign the edge reads are `s_i s_j`, with `s_i = sign(x_i)`. Two sign choices differing on S have different reads precisely on the cut δ(S). Thus distance is the minimum cut after identifying a vector with its simultaneous global flip. Nearest-codeword decoding corrects e errors if the distance is at least 2e+1. Conversely, take an all-positive configuration and flip a nontrivial minimum-cut shore. On a cut of size at most 2e, splitting the corrupted positions makes a transcript that could come from either configuration within e errors. The two configurations give different *union energies*, not just different signs: if their shore magnitudes sum to A,B>0 the square of the total moment changes by 4AB. The union energy is the sum of H_i minus the square of the total moment divided by total mass. This proves sharpness even if the sum alone is wanted.

In particular, for clean reads an arbitrary spanning tree suffices and n−1 probes on n active arms are necessary. A cycle detects one wrong edge but cannot correct one. Triangle checks on a complete graph test membership in the sign code; on a sparse graph the checks are products along a cycle basis and correction is governed by cuts, not triangle count. Reversing a shore is exactly the same edge mask as switching a directed tournament on that shore; this identifies the binary cut operation, not the resulting tournament isomorphism classes.

The wide-grid single-atom example realizes the lower bound also for optimized energies in that restricted model: choose a common stride L with the lower bound on replacing any one atom `Wa_i(L-|d_i|)^2/(W+a_i)` larger than the maximum marked-lift subunion cost, using finitely many marked subunions. This argument does not assert that arbitrary simultaneous lifts stabilize.

## Exact replay (Node.js)

```js
let probes=0, graphs=0;
for(let n=2;n<=5;n++){
 const pairs=[];
 for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) pairs.push([i,j]);
 const N=(1<<(n-1))-1, M=(1<<pairs.length)-1;
 const cuts=Array.from({length:N+1},(_,s)=>pairs.reduce((b,[i,j],r)=>b|((((s>>i)^(s>>j))&1)<<r),0));
 const pc=x=>{let c=0; for(;x;x&=x-1)c++; return c;};
 for(let G=0;G<=M;G++){
  const lambda=Math.min(...cuts.slice(1).map(x=>pc(x&G)));
  let d=Infinity;
  for(let s=0;s<=N;s++) for(let t=0;t<s;t++)
   d=Math.min(d,pc((cuts[s]^cuts[t])&G));
  if(d!==lambda) throw Error("distance");
  graphs++;
 }
 const W=3n, A=Array.from({length:n},(_,i)=>BigInt(i+1)), R=A.map((a,i)=>BigInt(i+2)*a);
 for(let s=0;s<=N;s++){
  const x=R.map((r,i)=>s>>i&1?-r:r);
  for(const [i,j] of pairs){
   const B=W+A[i]+A[j];
   const scaledG=B*(x[i]*x[i]/A[i]+x[j]*x[j]/A[j])-(x[i]+x[j])**2n;
   const Y=B*(R[i]*R[i]/A[i]+R[j]*R[j]/A[j])-R[i]**2n-R[j]**2n-scaledG;
   if(Y!==2n*x[i]*x[j]) throw Error("polarization");
   probes++;
  }
 }
}
console.log({graphs,probes});
```

Checked all 1,098 simple probe graphs on 2–5 vertices and 222 pair responses with unequal masses.
