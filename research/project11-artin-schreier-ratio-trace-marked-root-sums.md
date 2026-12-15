# Artin–Schreier ratio traces read an oriented difference of root sums

The [degree-60 fourth-face comparison](https://github.com/eliottcassidy2000/math/blob/6b8993df512bb7511067b5713306504452f2c4c9/research/project11-degree60-relative-residual-trace-exact-address.md) uses p=5 and a translated quadratic. Its two-pole calculation has a general monic equal-degree form.

Let p be prime, A∈F_p nonzero, and y^p−y=A. Identify the p conjugates as y+i (one Frobenius step adds A, so all are reached). Let F,G be monic of the same degree, and suppose G is square-free split over F_p. Write s(F)=−[X^(deg F−1)]F for its first Vieta coordinate (zero in degree zero), and similarly for G. Then

    Tr(F(y)/G(y)) = (s(F)−s(G))/A.

No splitting assumption is needed for the numerator; square-free splitting of the denominator ensures exactly the simple rational poles used in the proof.

**Proof.** Tr(1)=0, and the trace of 1/(y−v) is −1/A for every v∈F_p: use the logarithmic derivative in the conjugate variable of ∏_i(T+i)=T^p−T at T=y−v. Write F/G=1+Σ_{G(v)=0} C_v/(X−v), then compare X^(−1) at infinity. This gives Σ C_v=s(G)−s(F), hence the claim. For equally sized root sets U,V, the trace is exactly (ΣU−ΣV)/A. The earlier shifted quadratic has U={−c−1,−c+1}, V={−d−1,−d+1}, giving 2(d−c) when A=1.

## What a whole bank recovers

For a connected graph of named monic split square-free packets of this degree, orient each read i→j as Tr(F_i(y)/F_j(y)). After scaling by A, the edge reads equal s_i−s_j. They sum to zero on oriented cycles. On a spanning tree they recover all root sums up to a common translation of the vector, and one named root-sum anchor fixes all of them. They do not reconstruct the packets: over F5, root sets {0,1} and {2,4} give the same sum. With the common shift factored out, the full linear bank's exact distance is the edge connectivity of the underlying read graph: any nonconstant difference vector creates a nontrivial cut with no fewer changed edges, and the indicator of a minimum cut attains equality. This is the unrestricted root-sum model, not necessarily the distance for a constrained family of actual polynomial packets.

For p≡3 mod4 and distinct sums, pointing i→j when s_j−s_i is a square gives the induced Paley tournament on the sum labels. The trace calculates all those arrows, but the unmarked tournament drops the additive magnitudes and may collapse reconstruction. The [October torus/Paley voltage model](https://github.com/eliottcassidy2000/math/blob/4d65d40969b23543c7a28efbc3153c7a1a699e91/05-knowledge/results/torus_voltage_and_halfplane_forcing_20261020/geometric_forcing_bridges.md) similarly distinguishes quotient arrows from the voltage that remembers a marked lift. The [four-port trace decoder](https://github.com/eliottcassidy2000/math/blob/4d65d40969b23543c7a28efbc3153c7a1a699e91/05-knowledge/results/four_port_trace_decoder_sharp_dyadic_precision.md) needs named differential probes to recover arrows; this ratio instead reads a rank-one potential-difference structure, not general tournament differences. The [seven-comb phase-address calibration](https://github.com/eliottcassidy2000/math/blob/4d65d40969b23543c7a28efbc3153c7a1a699e91/01-canon/theorems/THM-2928-critical-seven-comb-grid-tensorization-and-drift-tariff.md) illustrates why normalized quotient size does not replace a common phase mark.

The signed read also differs from the [unnamed mod-25 quotient repair](https://github.com/eliottcassidy2000/math/blob/7b11dc6b0318fa24498c0cc3cbeed33dbfb2ca67/research/project11-hinge-equivariant-quotient-augmentation.md): the graph here takes edges on named packets, so an invariant orbit selection cannot be substituted for the spanning-tree anchor. A cross-face application still needs a common marked Artin–Schreier parameter A and comparison in the same field. This proves neither that the released elimination retains the first Vieta coordinate nor that the finite measurements descend together.

## Replay

The replay multiplies directly in F_p[y]/(y^p−y−A), using the elementary inverse ((y−v)^(p−1)−1)/A. Trace is minus the coefficient of y^(p−1). Tested 2,816 equal-degree split pairs across p=3,5,7,11 and every nonzero A there.

```js
console.log((()=>{
let st=19285627;const rand=()=>{st=(Math.imul(st,1664525)+1013904223)>>>0;return st;};let cases=0;
for(const p of [3,5,7,11]) {
 const m=x=>(x%p+p)%p,vec=(c,k)=>Array.from({length:p},(_,i)=>i===k?m(c):0);
 for(let A=1;A<p;A++){
  const invA=Array.from({length:p},(_,i)=>i).find(i=>m(i*A)===1);
  function mul(u,v){let z=Array(2*p-1).fill(0);
   for(let i=0;i<p;i++)for(let j=0;j<p;j++)z[i+j]=m(z[i+j]+u[i]*v[j]);
   for(let i=2*p-2;i>=p;i--){z[i-p]=m(z[i-p]+A*z[i]);z[i-p+1]=m(z[i-p+1]+z[i]);}
   return z.slice(0,p);}
  const root=r=>vec(-r,0).map((z,i)=>i===1?1:z);
  const ix=r=>{let y=vec(1,0);for(let e=0;e<p-1;e++)y=mul(y,root(r));y[0]=m(y[0]-1);return y.map(v=>m(invA*v));};
  const mask=()=>{let r=rand()%(1<<p);return Array.from({length:p},(_,i)=>i).filter(i=>r>>i&1);};
  for(let j=0;j<128;j++){
   const U=mask(),V=Array.from({length:p},(_,i)=>i);
   for(let i=p-1;i>0;i--){const k=rand()%(i+1);[V[k],V[i]]=[V[i],V[k]];}
   V.length=U.length;
   let z=vec(1,0);for(const u of U)z=mul(z,root(u));for(const v of V)z=mul(z,ix(v));
   if(m(-z[p-1])!==m(invA*(U.reduce((a,b)=>a+b,0)-V.reduce((a,b)=>a+b,0))))throw Error([p,A,U,V,z]);
   cases++;
  }
 }
}
return cases;
})());
```
