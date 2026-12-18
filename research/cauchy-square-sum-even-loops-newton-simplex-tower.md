# The square-sum even-loop lattice has an exact Newton moment tower

December 18, 2026. Extend [Gauss's integral label lattice](https://github.com/eliottcassidy2000/math/blob/6884e4864887d3d0a2dcb5407edd2ccd1fed5bca/research/square-sum-even-loop-integral-label-lattice.md). For even closed square-sum walks based at 1, let c_k be the alternating signed multiplicities of labels k². Write M_r=Σ k^r c_k. The affine transport only gives M_0=M_2=0; a higher-moment null experiment additionally sets every lower-degree moment to zero.

## All sizes, every degree

With labels k=2,…,m, use Newton coordinates z_j=Σ binom(k−2,j)c_k, 0≤j≤m−2. The transform is integral unimodular (its Pascal matrix is triangular with unit diagonal). The whole integer image for n≥29 is given by z_0=0 and 5z_1+2z_2=0; equivalently z_1=2t, z_2=−5t with arbitrary t and arbitrary z_3,…,z_(m−2). For 25≤n≤28, t must be zero and the remaining coordinates are again independent. In particular the signed root, cube and fourth-power reports are
    M_1=2t,
    M_3=−52t+6z_3,
    M_4=308t+14M_3+24z_4,
where coordinates outside the label range are zero. Thus after the root becomes visible, the cubic and quartic reports still retain concrete coupled congruences.

For r≥3, on the kernel of all lower moments the Newton relations read z_0=…=z_(r−1)=0, and M_r=r! z_r. If r≤m−2 and n≥25, the signed moment M_r has exact image r!·Z under these lower cancellations: set z_r=1 and lift through the unimodular transform and the established even-loop image. If r>m−2, the Vandermonde matrix on all m−1 labels implies c=0. Equivalently, the r-simplex label read binom(k−2,r) can change by one while every lower-degree polynomial reading and the underlying vertex transport stay unchanged. This is an exact signed figurate exchange, not a Pollock representation theorem.

## Earliest rungs

- Cubic: size 19 already gives M_3=±12 while M_1=M_2=M_0=0. Its entire cubic image is 12Z; size 20 is the first with the sharp unit M_3=6.
- Quartic with zero cubic: first at size 20, with exact image 24Z.
- Fifth degree with all lower moments zero: first at size 25, with exact image 120Z.
- Degree r≥6 with all lower moments zero: first at n=floor((r+2)²/2)+1, the first appearance of label (r+2)², and the exact image there is r!·Z.

For the small cases, at size 18 every fundamental loop vector in the based parity double cover vanishes; at size 19 the only nonzero fundamental loop vector up to sign is A=(−1,2,0,−2,1), on labels 2,…,6. At size 20 there is also B=(0,−1,3,−3,1). These have cubic values 12 and 6, fourth moments 192 and 108. Thus A−2B has cubic zero and fourth moment −24. The degree-five lower bound before size 25 is already forced by the number of labels. The size-19 witness itself is the shorter loop (1,3,6,19,17,8,1) in reverse order if the positive sign is desired.

## Replay for the small cuts

```js
function based(n){
 const m=Math.floor(Math.sqrt(2*n-1)), adj=Array.from({length:2*n},()=>[]);
 for(let x=1;x<=n;x++)for(let y=x+1;y<=n;y++){
  const k=Math.sqrt(x+y);if(!Number.isInteger(k))continue;
  for(let s=0;s<2;s++){
   const u=x-1+s*n,v=y-1+(1-s)*n;adj[u].push([v,k-2]);adj[v].push([u,k-2]);
  }
 }
 const seen=[],q=[0],out=new Set;seen[0]=Array(m-1).fill(0);
 for(const u of q)for(const [v,k] of adj[u]){
  const w=seen[u].slice();w[k]+=u<n?1:-1;
  if(!seen[v]){seen[v]=w;q.push(v);}
  else {const f=w.map((a,i)=>a-seen[v][i]);if(f.some(Boolean)){
   const s=Math.sign(f.find(Boolean));out.add(f.map(x=>s*x).join(","));
  }}
 }
 return [...out].sort();
}
if(based(18).length||based(19).join(";")!=="1,-2,0,2,-1"||
   based(20).join(";")!=="0,1,-3,3,-1;1,-2,0,2,-1")throw Error("small cuts");
```

The [March polygon/simplex staircase](https://github.com/eliottcassidy2000/math/blob/235b911a2a73cb7f7ad7cedcd96587b1ee6fdd11/07-reflections/the-polygon-simplex-staircase-trinity.md) supplies the falling-binomial coordinate; the [Pollock simplex carry atlas](https://github.com/eliottcassidy2000/math/blob/235b911a2a73cb7f7ad7cedcd96587b1ee6fdd11/05-knowledge/results/pollock_simplex_carries_20261201/README.md) motivates retaining the full moment ladder; and the [integral representation atlas](https://github.com/eliottcassidy2000/math/blob/235b911a2a73cb7f7ad7cedcd96587b1ee6fdd11/05-knowledge/results/simplex_tournament_mod18_20261205/INTEGER-REPRESENTATION-ATLAS.md) distinguishes these polynomial cancellations from geometry and tournament isomorphism.
