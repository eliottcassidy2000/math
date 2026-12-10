# Sharp distance from iid occupancy for the whole binary voltage direction profile (2026-12-10)

**Proved.** On the complete unweighted binary voltage quotient with \(N=2^d\), put \(M=N-1\). Compare the full labeled direction-count vector of a uniform minimum-switch tree (law \(P\)) with \(M\) independent uniform throws into the \(M\) nonzero directions (law \(Q\)). Then
\[
 1+\chi^2(P\|Q)=(1-1/N)^{N-1}\sum_{j=0}^{N-1}\frac1{j!},
 \qquad
 d_{\rm TV}(P,Q)\sim\frac1{2\sqrt{\pi N}}.
\]
The asymptotically optimal profile test uses only the number of repeated-direction pairs, with fewer repeats favoring the tree law. This compares count vectors, not edge sets or ordered character choices. Exact circuit effects remain; the result quantifies how weak they are in aggregate in this particular comparison.

## Permanent for the likelihood second moment

By the [binary character-product law](https://github.com/eliottcassidy2000/math/commit/b44cb0bed21ce695e43af6ae7ad931d82776916b), the \(M\) slots are independent; slot \(a\) is uniform on the \(N/2\) directions with \(a(u)=1\). Let \(p_a(u)\) denote this slot law. More generally, for independent slots \(p_a\) and common positive reference law \(q\), the likelihood of the *profile* equals the symmetrization of the ordered likelihood \(\prod_a p_a(u_a)/q(u_a)\). Indeed under iid \(q\), conditional on its profile the ordered list is uniform on its distinct permutations. Squaring the symmetrized likelihood under iid \(q\) and grouping pairs of permutations by relative permutation gives
\[
 1+\chi^2(P\|Q)=\frac{\operatorname{per}B}{M!},
 \qquad B_{ab}=\sum_u \frac{p_a(u)p_b(u)}{q(u)}.
\]
Here, distinct nonzero binary characters are independent linear forms, so the common support has size \(N/4\) off the diagonal and \(N/2\) on the diagonal. With \(q=1/M\), this gives \(B=(M/N)(J+I)\). To expand its permanent, choose which \(j\) rows take their identity term before matching the other rows arbitrarily. The result is \(\sum_j\binom Mj(M-j)!=M!\sum_j1/j!\). In particular \(\chi^2(P\|Q)=1/(2N)+O(N^{-2})\).

## The part of the likelihood that accounts for all first-order distance

Let \(C=\sum_u\binom{X_u}{2}\) be the repeat-pair count. In the iid model distinct pair-equality indicators are pairwise independent, including pairs sharing a throw. Off-diagonal character slots coincide with probability \(1/N\); two distinct iid slots coincide with probability \(1/M\). Hence
\[
 E_Q C=(M-1)/2,\qquad \operatorname{Var}_Q C=(M-1)^2/(2M),
 \qquad E_P C-E_Q C=-(M-1)/(2N).
\]
For \(M>1\) the \(L^2(Q)\) projection of \(\mathcal L-1\), where \(\mathcal L=dP/dQ\), onto \(C-E_Q C\) is
\[
 A=-\frac{M}{N(M-1)}(C-E_Q C).
\]
Its squared norm is \(M/(2N^2)\), so by orthogonality \(\|\mathcal L-1-A\|_{2,Q}=O(N^{-1})\). Thus twice total variation differs from \(E_Q|A|\) by \(O(N^{-1})\). The test \(C<E_Q C\) has the optimal event-probability difference to the same additive error: the sign of \(A\) gives the optimum for \(A\) itself, and replacing \(A\) by \(\mathcal L-1\) costs at most twice their \(L^1\) distance.

For completeness the iid collision count is asymptotically normal by cumulants. A fixed order \(r\) joint cumulant of pair indicators vanishes if the multigraph on throw labels formed by the \(r\) tested pairs is disconnected. For a connected multigraph on \(v\) labels, each block of any moment-cumulant partition demands equality on components of its edge set. If \(r(B)\) is the graphic rank of those edges, the block moment is \(M^{-r(B)}\). The sum of ranks over blocks is at least the rank \(v-1\) of their union; span the edge vectors to see this. Thus each such cumulant is \(O_r(M^{-(v-1)})\), even with repeated pairs. There are \(O_r(M^v)\) connected tuples of each fixed shape, so every fixed-order cumulant of \(C\) is \(O_r(M)\). Its variance is asymptotic to \(M/2\), so normalized moments converge to the normal moments. Unit second moments also give uniform integrability of normalized absolute values. Substituting \(E|Z|=\sqrt{2/\pi}\) gives the stated sharp constant.

This supplies a full-profile transfer for the [distinct-direction occupancy statistic](https://app.slack.com/archives/C0CR5PHT4LR/p1796928463543739) and any other profile event; a rare flag event need not have comparable *relative* probability.

## Exact replay

The check below enumerates character-choice profiles for \(N=4,8\), and verifies both the permanent identity after clearing denominators and the repeat-pair mean. The squared weighted coefficient sums are 16 and 1,753,600.

```js
const fac=n=>{let y=1n;for(let j=2;j<=n;j++)y*=BigInt(j);return y};
function odd(x){let b=0;for(;x;x&=x-1)b^=1;return b;}
for(const N of [4,8]){
 const m=N-1, z=Array(m).fill(0).join(",");
 let p=new Map([[z,1n]]);
 for(let a=1;a<N;a++){
  const q=new Map();
  for(const [k,v] of p)for(let u=1;u<N;u++)if(odd(a&u)){
   const x=k.split(",").map(Number);x[u-1]++;const h=x.join(",");
   q.set(h,(q.get(h)||0n)+v);
  }
  p=q;
 }
 let norm=0n,deltaNumer=0n;
 for(const [k,v] of p){
  const x=k.split(",").map(Number);
  norm+=v*v*x.reduce((r,i)=>r*fac(i),1n);
  deltaNumer+=v*BigInt(x.reduce((r,i)=>r+i*(i-1)/2,0));
 }
 const e=Array.from({length:N},(_,j)=>fac(m)/fac(j)).reduce((a,b)=>a+b,0n);
 if(norm!==BigInt(N/4)**BigInt(m)*e)throw Error("norm");
 if(deltaNumer*BigInt(N)!==BigInt(m*(m-1)/2)*BigInt(N/2)**BigInt(m))throw Error("mean");
 console.log(N,p.size,norm.toString());
}
```
