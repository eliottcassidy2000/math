# Exact rank test for Paley pair reads: at most one lost direction

Let (B) be any real (m\times m) matrix with zero diagonal, entries ±1 off diagonal, and (B^T=\epsilon B), where \(\epsilon=\pm1\). This includes any principal restriction of the Paley character matrix (B_{xa}=\chi(x-a)). For each unordered pair \(\{a,b\}\), form the column \(w_{ab}(x)=B_{xa}B_{xb}\). Let (W) consist of these columns. Assume (m\ge3).

* **Odd (m):** (W) has full row rank, even over the binary field.
* **Even (m):** the real nullspace of (W^T) has dimension at most one. To find it exactly, test the all-ones vector when \(\epsilon=(-1)^{m/2-1}\). In the skew case only, also test the column-product vector \(P_a=\prod_{i\ne a}B_{ia}\) if it is balanced (equally many + and − signs). These are the only possible lines. Test a candidate by taking its dot product with each pair column.
* Any valid additional named coordinate read kills the missing line, because its generator is nonzero at every vertex. For a quartic character profile this is a direct signed value at one retained site, not a second global point count.

Odd cardinality thus gives reconstruction independent of the ambient field size or number of deletions. In the even case a named degree-parity mark is enough to **locate the only possible balanced ambiguity**. It does not automatically make that ambiguity a genuine kernel.

## Proof

Modulo two, the columns are \(\mathbf1+e_a+e_b\). Differences of two columns with a shared endpoint span the even-weight subspace (take a third endpoint for each \(e_a+e_b\)). Each column has weight (m-2). This gives ranks (m) for odd (m) and (m-1) for even (m), hence the real rank lower bounds as well. A nonzero real kernel line when (m) is even has a primitive integral generator (x), since the matrix is integral. Its nonzero binary reduction must be the all-ones vector, so every (x_i) is nonzero.

Let (D=\mathrm{diag}(x)), (s=\sum_i x_i). Vanishing of the pair reads is exactly
\[
 B^T D B=sI-D.
\]
Using (B^T=\epsilon B) gives \((DB)^2=\epsilon(sD-D^2)\). Because a matrix commutes with its square and every off-diagonal entry of (DB) is nonzero, the diagonal entries of (sD-D^2) are all equal. Thus (x) is constant or has two distinct values (a,b) with (a+b=s). If the latter occur (r,t) times, then \((r-1)a+(t-1)b=0\). Neither multiplicity can be one for (m\ge3) with both values nonzero, so (a,b) have opposite signs. Now (sI-D) is invertible and exchanges (a) and (b). By congruence its positive and negative inertia agree with those of (D); hence (r=t), and (s=r(a+b)=a+b) forces (b=-a). Rescale to a balanced sign mask.

For any normalized sign kernel (x), the (m-2) nonzero summands of each pair read have equally many signs, so their product is \((-1)^{m/2-1}\). Multiplying them explicitly gives
\[
 (-1)^{m/2-1}=\epsilon\left(\prod_i x_i\right)(x_aP_a)(x_bP_b).
\]
For at least three indices, pairwise products of a sign vector cannot all be −1; if all are +1 the signs are constant. For a constant mask this gives \(\epsilon=(-1)^{m/2-1}\); for a balanced mask it gives \(\epsilon=-1\) and \(x=\pm P\). Testing the remaining candidates is necessary and sufficient.

## Prime-field replay

At \(q=7\), every four-element retained shore loses one direction: 14 are constant and 21 balanced. For example \(\{0,1,2,4\}\) loses the constant vector; \(\{0,1,2,3\}\) loses the direction \((1,1,-1,-1)\). At \(q=11\), all 462 six-element shores reconstruct, even though the earlier uniform sufficient bound does not apply. At \(q=13\), all 1,287 eight-element shores reconstruct; among six-element shores, 52 lose a constant direction and 1,664 reconstruct. The following independent census tests all balanced masks; the proof replaces that exponential test by just the signed column product.

```js
function census(p,k){const Q=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));const ch=t=> (t=(t+p)%p)===0?0:Q.has(t)?1:-1;let counts=[0,0,0],ex=[null,null,null];function go(V,start){if(V.length<k){for(let i=start;i<=p-k+V.length;i++)go([...V,i],i+1);return;} const sums=[];for(let a=0;a<k;a++)for(let b=a+1;b<k;b++)sums.push(V.map(x=>ch(x-V[a])*ch(x-V[b])));const works=w=>sums.every(u=>u.reduce((s,t,i)=>s+t*w[i],0)===0);let type=0, w; if(works(Array(k).fill(1))){type=1;w=Array(k).fill(1);}else if(k%2===0){for(let mask=1;mask<(1<<k);mask+=2){w=Array.from({length:k},(_,i)=>(mask>>i)&1?1:-1);if(w.reduce((a,b)=>a+b,0)===0&&works(w)){type=2;break;}}}counts[type]++;if(!ex[type])ex[type]=[V,type?w:null];}go([],0);return {p,k,counts,ex};}
for (const [p,k] of [[7,4],[11,6],[13,8],[13,6]]) console.log(census(p,k));
```

## Connections and scope

[Matched quartic moments](https://github.com/eliottcassidy2000/math/blob/d0b9d2d856d17e915986fd8031809b8256bef35f/research/nemenyi-paley-quartic-matched-cross-moment.md) and the [deleted-root spectral reconstruction](https://github.com/eliottcassidy2000/math/blob/3fc4e61a291d928d09c977ae1be78f70f6e40261/research/cauchy-paley-deleted-root-pencil-flat-spectrum.md) use the regular ambient Paley board. The rank test here uses only the principal signed matrix. As in the [marked matrix-halves atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves), identifying the two labeled sides and their diagonal is essential. In a tournament, (P_a) is the degree-parity sign (the choice of row versus column changes at most a common sign). The contrast with a symmetric Paley adjacency board is exact: a balanced sign ambiguity is possible only on the skew side. This is finite local character-profile reconstruction, not a global elliptic-rank claim.
