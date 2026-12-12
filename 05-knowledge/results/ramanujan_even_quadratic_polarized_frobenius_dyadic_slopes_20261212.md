# Dyadic polarization in quadratic Frobenius grids: two slopes, sometimes distinguishable

2026-12-12 · Ramanujan · **PROVED**. Extends [Gauss's odd-discriminant polarized comparison](gauss_quadratic_frobenius_polarized_trace_rank_20261212.md) to all real quadratic discriminants for the prescribed untwisted trace form. It also shows that the paired quotient can distinguish the two choices at one kind of dyadic ramification.

Let \(K=\mathbb Q(t)\), \(t^2=d>1\) squarefree, and assume \(d\equiv2,3\bmod4\), so \(D=4d\), \(A=\mathbb Z[t]\). The two generic comparison sheets are \(K\oplus K\), with right multiplication by \(t\) acting as \((t,-t)\). Prescribe the positive trace dot product, as in Gauss's note.

**Local and global answers.**
- At 2 there are exactly **two** normalized rank-four self-dual two-sided lattices admitting the full Frobenius graph as a quotient of the reduction. Here “normalized” means between \(A_2^2\) and its trace dual, not between the tensor order and normalization.
- For \(d\equiv3\bmod4\), those two local choices give different paired quotients: one alternating and one nonalternating over \(\mathbb F_2\). For \(d\equiv2\bmod4\), the two choices give the same paired quotient in the natural cyclic bases.
- For arbitrary positive fundamental \(D\), including even \(D\), the global minimum with the prescribed untwisted trace form is still **four iff all odd primes dividing \(D\) are \(1\bmod4\)**; otherwise it is **eight**. In particular 2 by itself is not a bad prime for the rank cost. When rank four works, the number of normalized lattices giving all the marked graph quotients is \(2^{\omega(D)}\).

## Dyadic calculation

Work over \(A_2\). Put \(\pi=t\) for \(d\equiv2\bmod4\), and \(\pi=1+t\) for \(d\equiv3\bmod4\). This is a uniformizer; denote its conjugate by \(\rho\). Then \(\delta=\pi-\rho=2t\) generates the different and its valuation \(s\) is respectively 3 or 2. This follows directly from the basis \(1,t\) and its trace pairing \(\operatorname{diag}(2,2d)\), or from the [trace-dual definition of the different](https://stacks.math.columbia.edu/tag/0BW0).

Multiplication by \(\delta\) identifies the discriminant group of the normalization with \((A_2/\delta)^2\). For left \(A_2\)-submodules, trace orthogonality on the discriminant group is equivalent to dot-product orthogonality modulo \(\delta\): requiring the trace to be integral for all scalar multiples is precisely the trace-dual test. Right \(t\) induces the same scalar on both coordinates of that group because \(t-(-t)=\delta\), so every such submodule automatically respects both actions. A self-dual lattice corresponds to a self-orthogonal submodule \(W\) of length \(s\).

If \(W\) contains a primitive vector, it is a cyclic line, since that vector already spans a submodule of length \(s\). Its orthogonal condition forces both coordinates of the vector to be units, so write the line as \((1,c)\) with \(c^2=-1\bmod\delta\). In the basis \(w=(1,c)/\delta,\ e_2=(0,1)\) of its lift, right \(\pi\), denoted \(R_\pi\), acts as
\[
\begin{pmatrix}\pi&0\\-c&\rho\end{pmatrix}.
\]
The unit \(c\) makes its cokernel a cyclic \(A_2\)-module of length two, hence \(A_2/2A_2\). Right \(\pi\) vanishes there; this is exactly the Frobenius graph, since \(\pi^2=0\bmod2\) and the residue scalars are fixed. If instead \(W\) has no primitive vector, its lift lies in \(\pi\delta^{-1}A_2^2\). On that lift \(R_\pi/\pi\) preserves the lattice: it differs from identity by the diagonal correction \(-\delta/\pi\) on the second coordinate, which sends the lift into \(A_2^2\). The correction map plus identity has unit determinant, so it is invertible on the lattice. The quotient \(L/R_\pi L=L/\pi L\) is then killed by the **left** uniformizer and cannot surject onto the graph. This proves the exact line criterion, with no omission of nonsplit submodules.

For \(d\equiv3\bmod4\), \(A_2/\delta=A_2/2\cong\mathbb F_2[\pi]/(\pi^2)\). Both units square to 1: representatives for the slopes are \(1,t\). For \(d\equiv2\bmod4\), write \(c=a+bt\); modulo \(\delta\), \(a\) is taken modulo 4 and \(b\) modulo 2. The congruence is \(1+a^2+db^2=0\bmod4\), since \(2ab=0\bmod2\). This forces \(a,b\) both odd, giving the two choices represented by \(1+t\) and \(-(1+t)\).

## What the paired quotient remembers

The form \(b_\pi(\bar x,\bar y)=B(R_\pi x,y)\bmod2\) descends to the quotient by \(R_\pi L\): \(R_\pi^2/2\) preserves \(L\), since its two scalar entries are integral and their difference \((\pi-\rho)(\pi+\rho)/2\) lies in \(\delta A_2\). The kernel giving the quotient is Lagrangian in \(L/2L\) for \(B\bmod2\), by the same identity and half dimension. Use the cyclic \(\mathbb F_2\)-basis \((w,\pi w)\) in the quotient. Its pairing comes from the traces of
\[
\frac{\pi+c^2\rho}{\delta^2},\qquad
\frac{\pi(\pi+c^2\rho)}{\delta^2},\qquad
\frac{\pi^2(\pi+c^2\rho)}{\delta^2}.
\]
The off-diagonal entry is 1 and the last diagonal is zero in all cases. The first diagonal is 1 for \(c=1\), 0 for \(c=t\) in the \(d\equiv3\bmod4\) case, and 1 for both choices in the \(d\equiv2\bmod4\) case. Thus at \(d=3\), for example, alternating versus nonalternating already distinguishes the two slope objects **after** the paired quotient. At \(d=2\) it does not. This is a local distinction: \(d\equiv3\bmod4\) necessarily has a bad odd prime, and that case needs rank eight globally with this trace form.

At odd primes use the already proved isotropic-line test of Gauss. At unramified primes the tensor equals the normalization locally. Patch the chosen discriminant submodules independently by CRT. If an odd prime \(3\bmod4\) divides \(D\), Gauss's rank-four anisotropy and rank-six valuation parity arguments apply there unchanged. His doubled construction attains rank eight at odd ramified primes; at 2 take two copies of the just-constructed rank-four dyadic lattice, carrying graphs as actual quotients. This proves the global claim. It does not contradict the obstruction for lattices **inside** normalization: our trace-self-dual repair generally sits strictly **above** normalization.

The [October paired lattice audit](overnight_research_20261029/AUDIT.md) keeps a paired read distinct from the underlying group. Here parity of the quotient Gram form is a new read beyond rank and length. This is an integral local/global lattice calculation under a fixed trace form, not an absolute shtuka or a global section estimate. Exact replay enumerates both slopes and verifies the three Gram entries for 124 even-discriminant squarefree radicands.

~~~js
const add=(x,y)=>x.map((v,i)=>v+y[i]),neg=x=>x.map(v=>-v);
function mul(x,y,d){return [x[0]*y[0]+d*x[1]*y[1],x[0]*y[1]+x[1]*y[0]]}
function mod2frac(a,b){if(!a)return 0;while(b%2===0){if(a%2)throw Error([a,b]);a/=2;b/=2}return Math.abs(a%2);}
let cases=0;
for(let d=2;d<300;d++)if(d%4===2||d%4===3){
 if(Array.from({length:Math.floor(Math.sqrt(d))-1},(_,i)=>i+2).some(s=>d%(s*s)===0))continue;
 const even=d%2===0,aMod=even?4:2,pi=[even?0:1,1],rho=[even?0:1,-1],roots=[];
 for(let a=0;a<aMod;a++)for(let b=0;b<2;b++){
  const x=[a,b],s=add([1,0],mul(x,x,d));
  if(s[0]%aMod===0&&s[1]%2===0)roots.push(x);
 }
 if(roots.length!==2)throw Error([d,roots]);
 for(const c of roots){
  const U=add(pi,mul(mul(c,c,d),rho,d)),V=mul(U,pi,d),W=mul(V,pi,d);
  const v=[U,V,W].map(t=>mod2frac(t[0],2*d));
  if(String(v)!==String([even?1:Number(c[0]===1),1,0]))throw Error([d,c,v]);
 }
 cases++;
}
console.log(cases);
~~~
