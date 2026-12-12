# Every triangular minimum word of the four-port frame is physical

[Hadamard's decoder](https://github.com/eliottcassidy2000/math/blob/e1c3428064eb9a7626ed98b870ca72a5d50f2814/05-knowledge/results/hadamard_doubly_regular_tight_frame_four_port_decoder_20261212.md) uses the known doubly regular reference A, X=I+A, and reads B=X S X^T for an unknown regular tournament S. Each coordinate is a four-port fourth-trace contrast divided by 64. It corrects one arbitrary pair error using zero row sums. The example showing that no read can be omitted while retaining one-error correction was on the ambient real skew space. **In this same frame, the impossibility already holds on actual regular tournaments**, for every reference and every omitted pair.

Fix any three distinct labels a,b,c and put
```
u = X^T(e_a−e_c)/2,  v = X^T(e_b−e_c)/2,
Δ = 2(uv^T−vu^T).
```
The entries of X are signs. At a given coordinate, (u_i,v_i) is either (0,0), (s,0), (0,s), or (s,s) for a common s in {−1,+1}, since both differences use the same reference entry X_ci. All two-coordinate determinants are in {−1,0,1}. Thus Δ is skew with entries in {−2,0,2}. Its row sums vanish because X1=1 implies both u and v have zero sum.

Orient the support of Δ by its signs. Its in- and out-degrees agree at every vertex. Each support degree is therefore even, and the complement in the odd complete graph has even degrees too. Orient each component of that complement along Euler tours. Combine this common complementary orientation with the support orientation for S_+, and with the reversed support for S_−. Both are actual regular tournaments, with S_+−S_−=Δ.

By XX^T=(n+1)I−J,
```
X Δ X^T = ((n+1)^2/2) ((e_a−e_c)(e_b−e_c)^T−(e_b−e_c)(e_a−e_c)^T).
```
The difference is supported on exactly the three probe pairs of the designated triangle. The full physical code therefore has minimum coordinate distance exactly three, since every nonzero balanced skew difference uses at least three edges and X is invertible. It corrects one arbitrary error, but not two. After omitting any one read, take a triangle containing it. The two resulting physical words differ on at most two remaining coordinates; an adversarial received word is then within one error of both. No rounding or nonlinear decoding can fix that ambiguity for this punctured bank. This is a statement about this fixed reference frame, not an optimality theorem for all choices of four-port probes or for doubly regular unknown boards.

## Exact replay

All 2,941 probe triangles on five Paley references: check the allowable entry set and zero row sums of Δ, and the exact image. The Euler-orientation argument above certifies the two completions for each case.

```js
for (const n of [3,7,11,19,23]) {
 const R=new Set(Array.from({length:n-1},(_,i)=>(i+1)**2%n));
 const X=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j||R.has((j-i+n)%n)?1:-1));
 let total=0;
 for(let a=0;a<n;a++) for(let b=a+1;b<n;b++) for(let c=b+1;c<n;c++){
  const u=X[a].map((x,i)=>(x-X[c][i])/2), v=X[b].map((x,i)=>(x-X[c][i])/2);
  const D=u.map((x,i)=>v.map((y,j)=>2*(x*y-v[i]*u[j])));
  if(D.some(r=>r.some(x=>Math.abs(x)>2)||r.reduce((s,x)=>s+x,0)!==0))throw Error("illegal difference");
  const p=X.map(r=>r.reduce((s,x,i)=>s+x*u[i],0)), q=X.map(r=>r.reduce((s,x,i)=>s+x*v[i],0));
  let nz=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const z=2*(p[i]*q[j]-q[i]*p[j]);
   if(z){nz++;if(![a,b,c].includes(i)||![a,b,c].includes(j)||Math.abs(z)!==(n+1)**2/2)throw Error("wrong support or size");}
  }
  if(nz!==3)throw Error("triangle disappeared"); total++;
 }
 console.log(n,total);
}
```
