# Exact kernel descent for coupled Frobenius orders: strict wild savings

For a fixed finite local algebra, the existence and maximality of Frobenius-compatible integral orders belong to the standard \(\Lambda_p\)-order framework of [Borger–de Smit](https://arxiv.org/abs/0801.2352). Here is a direct exact lattice calculation in the **marked repeated-field shift**, where the [projection envelope](https://github.com/eliottcassidy2000/math/blob/254cf56bf6e3fddca2ff98467e43648a4320d49b/research/frobenius-transient-coupled-orders-sharp-quadratic-leading-cost.md) is sharp in the tame case but does not give the wild minimum. Coupling really can save index in the *same* repeated field, not just in a tower with fields changing from step to step.

## Kernel descent and a stopping certificate

Let \(\Omega\) be the normalization and \(S\) the fixed integral-normalization endomorphism. Assume one full compatible order \(O_*\subseteq\Omega\) is known. Start \(O_0=\Omega\), and iterate
\[
 O_{j+1}=\{a\in O_j:S(a)-a^p\in pO_j\}.
\]
On the special fiber of \(O_j\) this is the equalizer of two \(\mathbf F_p\)-algebra maps, hence a subalgebra and an \(\mathbf F_p\)-linear kernel. Its full preimage is an order containing \(pO_j\); it is \(S\)-stable since \(S\) commutes with taking powers. Every compatible suborder stays in every \(O_j\) by induction. Each strict step decreases the integral index budget by at least a factor of \(p\), so stabilization occurs after at most \(\log_p[\Omega:O_*]\) strict steps. At stabilization the lattice itself satisfies the required congruence, hence is **the unique largest order**, not just an upper or lower bound on minimal index. The per-step dimensions are a reproducible certificate: a rank \(c_j\) means a factor \(p^{c_j}\) in the index. The stopping test is zero rank in the **current** lattice, not in the normalization.

For the marked shift on \(\mathbf Q_p\times K^r\), subtract the scalar diagonal and work on the root kernel alone; the shift there is \(S(x_1,\ldots,x_r)=(0,x_1,\ldots,x_{r-1})\). The scalar contribution \(a-a^p\) vanishes mod \(p\), so nothing is lost. The [uniformizer staircase](https://github.com/eliottcassidy2000/math/blob/c978327dfb278a3478b71b8b06477ea0d20befe7/research/frobenius-transient-uniformizer-ideal-sharp-index.md) is a known feasible \(O_*\). Each step replaces the kernel basis by a basis of the indicated mod-\(p\) kernel lifted integrally, with the pivot-complement columns multiplied by \(p\).

## Exact finite wild controls

Take \(p=2\) and \(K=\mathbf Q_2(\pi)\) with \(\pi^e=2\) (Eisenstein, with \(\mathbf Z_2[\pi]\) the valuation ring). In the fixed monomial coordinates the index exponents of the full coupled optimum at \(r=1,\ldots,5\) are:

| \(e\) | Exact coupled exponents in increasing \(r\) |
|---:|:---|
| 2 | 2, 6, 11, 18, 27 |
| 3 | 3, 9, 17, 27, 40 |
| 4 | 4, 11, 21, 34, 51 |
| 5 | 5, 14, 27, 44, 65 |
| 6 | 6, 16, 31, 51, 77 |
| 7 | 7, 20, 38, 62, 92 |
| 8 | 8, 21, 40, 66, 99 |

The isolated-profile exponent here is \(er(r+1)/2\). Already \(e=2,r=3\) yields rank losses \(5,3,1,1,1\) before rank zero, giving index \(2^{11}\) versus \(2^{12}\); the full projection depths are \(4,2,1\), versus the isolated profile \(6,4,2\). At \(e=8,r=5\) the loss sequence is \(33,25,17,11,6,3,2,1,1\), giving 99 rather than 120. These are exact maximal orders by the stopping lemma; no extrapolation to a closed all-\(r\) wild formula is used. This calculation is also distinct from the [varying cyclotomic fields](https://github.com/eliottcassidy2000/math/blob/89ffde4ccf97f2a611708dda928f0a6cd11b7dc1/research/cyclotomic-coupled-frobenius-staircase-maximal-order.md).

## Replay in integer arithmetic

Here B stores basis columns, and I/den stores rows of its inverse. Tracking both makes even the basis changes in the residue kernel exact; there is no floating-point elimination. Before each residue reduction the code checks that the divided coordinates really are integral.

~~~js
function run(e,r){
 const n=e*r;
 let B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 let I=B.map(v=>[...v]), den=1n, hist=[];
 function sq(x){
  const y=Array(n).fill(0n);
  for(let b=0;b<r;b++)for(let i=0;i<e;i++)for(let j=0;j<e;j++)
   y[b*e+(i+j)%e]+=x[b*e+i]*x[b*e+j]*(i+j>=e?2n:1n);
  return y;
 }
 for(;;){
  const cols=B.map(x=>{
   const y=sq(x).map((z,i)=>(i<e?0n:x[i-e])-z);
   return I.map(w=>{let t=w.reduce((a,z,i)=>a+z*y[i],0n);
    if(t%den)throw Error("nonintegral coordinate");return Number((t/den)&1n);});
  });
  let q=0;
  for(let i=0;i<n;i++){
   const j=cols.findIndex((v,j)=>j>=q&&v[i]);
   if(j<0)continue;
   [cols[j],cols[q]]=[cols[q],cols[j]];
   [B[j],B[q]]=[B[q],B[j]];
   [I[j],I[q]]=[I[q],I[j]];
   for(let k=q+1;k<n;k++)if(cols[k][i]){
    cols[k]=cols[k].map((v,t)=>v^cols[q][t]);
    B[k]=B[k].map((v,t)=>v+B[q][t]);
    I[q]=I[q].map((v,t)=>v-I[k][t]);
   }
   q++;
  }
  if(!q)return [hist.reduce((a,b)=>a+b,0),hist];
  hist.push(q);
  for(let i=0;i<n;i++)if(i<q)B[i]=B[i].map(x=>2n*x);
  else I[i]=I[i].map(x=>2n*x);
  den*=2n;
  if(hist.reduce((a,b)=>a+b,0)>e*r*(r+1)/2)throw Error("staircase bound");
 }
}
for(let e=2;e<=8;e++)for(let r=1;r<=5;r++)console.log(e,r,run(e,r));
~~~

This finite equalizer algorithm compares marked orders under one prescribed lift. It does not construct an absolute shtuka or turn the scalar class-invariance hypothesis into a multiplication map.
