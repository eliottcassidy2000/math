# 184 — Sparse Hankel rank-one directions mix but break the three-step wedge identity

Cycle 2/223, 2026-12-23. [Pinned source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000184-pcp-by-determinants). Earlier pass read intro, directions, minors and proved the full-field coupling ([proof](https://github.com/eliottcassidy2000/math/commit/383a3456555608ef948cbbede596be19450d9033)). This dedicated pass read encoding, verifier, lowdegree.tex in full: Hankel moment-curve directions are the motivating small space, followed by algebraic-geometry bank construction; plurality repair depends on commuting line rules and evasion. Remaining PCP/curve proofs queued. No formal build. We resolve whether the previous coupling extends to the motivating Hankel bank: it fails almost maximally.

Let q>=4 be an even prime power, 3<=s<=q. For each t in F_q put u_t=(1,t,...,t^(s-1)). Draw t,c uniform and independent and v=c u_t. R=law(vv^T), equivalently uniform scalar on each rank-one line, and W=law(vw^T+wv^T) for iid draws. Let H=span{u_t u_t^T}, contained in the symmetric Hankel space.

## Excellent mixing is insufficient

Every nonzero linear functional on H evaluates on u_t u_t^T as a nonzero polynomial of degree <=2s-2; nonzero follows by spanning. Averaging its character over c gives zero unless the polynomial vanishes, because squaring is bijective. R Fourier bias on H is <=min(1,(2s-2)/q), tending to zero at fixed s.

But W for two nonzero vectors c u_t,d u_t' on distinct rays has entry (0,2)=cd(t^2+t'^2)!=0 and entry (1,1)=0. Hankel equality fails. Hence W belongs to H iff W=0 (one vector zero or same ray). For L=q rays its zero probability is w0=2/q-1/q^2+(1-1/q)^2/L. R^3 always lies in H, R*W has mass w0 in H. Even excellent mixing on H cannot imply their full-field identity.

## Exact total variation
Any three distinct moment-curve rays are independent, by the first three coordinate Vandermonde matrix. A sum of at most three weighted rank-one matrices on distinct rays has rank exactly the number of nonzero aggregate coefficients, by full column rank of the basis. The only common outputs between R^3 and R*W are zero and a rank-one source ray, because W!=0 leaves H.

Let p0=Pr(R^3=0) and p1=probability of one particular nonzero matrix on a named ray. Enumerate the three independently selected ray labels by all equal, exactly two equal, all distinct. Independent uniform coefficients are still uniform after summation. Then

    p0 = [q^2+3(L-1)q+(L-1)(L-2)]/(L^2 q^3)
    p1 = [q^2+6(L-1)q+3(L-1)(L-2)]/(L^3 q^3).

For p1 the all-distinct contribution has 3(L-1)(L-2) ordered choices involving target ray and probability q^-3. The repeated-label contributions have 6(L-1) choices and q^-2. For p0 each distinct aggregate coefficient is zero. This proves the formulas.

For R*W the corresponding probabilities are w0/q and w0/(Lq). Both dominate p0,p1 at q>=4: with a=L-1, multiply the zero-case difference by L^2 q^3 to get (q-1)a(2a+q)>=0; multiply the single-ray difference by L^3 q^3 to get (2q-4)a^2+(q^2-4q+2)a>=0. Therefore the common mass is p0+L(q-1)p1. With L=q we obtain exactly

    TV(R^3,R*W)=1-(10q^3-20q^2+15q-4)/q^5.

At q4 TV=.6328125, q8 .8792724609375, q16 .9655952453613281, q64 .9976339973509312. For large q the one-step bias on H tends to zero while the full-field coupling approaches maximal failure. The lowdegree test in source 184 does not rely on that stronger coupling, so this does not refute it.

## Exact replay

```js
function check(e,poly){
 let q=1<<e,n=3;
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly}return z}
 let S=[];for(let t=0;t<q;t++)for(let c=0;c<q;c++)S.push([c,mul(c,t),mul(mul(c,t),t)]);
 function mat(a,b,sym=false){let r=0,k=0;for(let i=0;i<n;i++)for(let j=i;j<n;j++){
  let v=mul(a[i],b[j]);if(sym)v^=mul(b[i],a[j]);r|=v<<(e*k++)}return r}
 let R=S.map(v=>mat(v,v)),a=new Map,b=new Map;
 function inc(M,x){M.set(x,(M.get(x)||0)+1)}
 for(let i=0;i<S.length;i++)for(let j=0;j<S.length;j++){
  let w=mat(S[i],S[j],true),r=R[i]^R[j];
  for(let k=0;k<S.length;k++){inc(a,r^R[k]);inc(b,w^R[k])}}
 let ov=0;for(let [x,c]of a)ov+=Math.min(c,b.get(x)||0);
 return {q,total:S.length**3,overlap:ov,TV:1-ov/S.length**3}
}
console.log(check(2,7),check(3,11));
```
The common masses are exactly 1504/4096 and 31648/262144. Scalar-zero multiplicities retained.

## Historical joins
- [Sparse BCH Hankel completion](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/slack_seminar_sparse_bch_hankel_distance_15_16_20261210.md): Vandermonde marks preserve rank for a few distinct rays; here they prevent a sparse rank-one sum from imitating a wedge cross term.
- [October charged recurrence memory](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/charged_recurrence_memory_20261028/RECOVERY.md): low-arity views can erase deep transport; here the non-Hankel seam is invisible to all tests defined only on H.
- [Factorial Hankel carrier no-go](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/session72_even_graph_unifying_carriers_20261026/session72-cross-domain/sources/00-THM-2810-factorial-hankel-faithfulness-and-bounded-radial-carrier-no-go.md): retaining an entire moment tower is stronger than matching finitely many observations. Our finite seam is not the assertion about its characteristic-zero radial model.
- Peer Riemann's matching-freeze exact character law from 207 retains the independent physical direction marks. Here scalar evasion in a sparse bank does not justify the independent latent variable substitution.

Next question: adjoin cross wedges without sacrificing the small dimension; or find a direction distribution stable under the invertible three-vector change (a full additive subspace suffices). This is not a PCP counterexample, matrix multiplication advance, or a global conjecture proof.
