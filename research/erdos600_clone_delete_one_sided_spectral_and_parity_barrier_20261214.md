# One-sided spectral and triangle-parity barriers to #600 batch cloning

In a d-regular cap-one graph on n vertices, let λ=max(0,λ_max(A|1⊥)), with A the adjacency matrix. For any disjoint deleted and cloned sets U,V of size k and r=k/n, the batch clone/delete operation with one clone per donor satisfies
```
gain ≤ k[d(r−1/2)+(2−r)λ] − 3 t(U).
```
Here t(U) counts triangles entirely in U. In particular, if λ=o(d), **no batch with k<(1/2−O(λ/d))n can improve**. If a batch does improve, at most (5/3)λk old triangles meet U oddly. These are barriers to this operation, not to other edits or to [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean). An explicit cap-one family realizes λ/d=O(n^(−1/4)); it is not claimed extremal.

## Exact identity: a quadratic gain minus a page bill

Use the [sharp degree-only batch ledger](https://github.com/eliottcassidy2000/math/blob/1b8f7270194a83174720945651246031e78df339/research/erdos_600_simultaneous_clone_delete_sharp_regular_barrier_20261214.md). Let f=1_V−1_U, w=1+f. Each original triangle projects to a complete tripartite lifted triangle with parts of sizes w at its vertices, or disappears if a part is empty. Each old or new edge projects to its unique supporting original triangle, so the gain is exactly
```
gain = ⟨d_vector,f⟩ + (1/2) fᵀ A f − P,
P = Σ_(u∈U) Σ_({x,y} in the triangle link of u) w_x w_y.
```
This follows by first counting edge multiplicities w_x w_y regardless of support, and then charging the deleted third vertex of each unique page. Regularity and |U|=|V| cancel the linear term. The one-sided spectrum gives (1/2)fᵀAf≤λk. The bill P is at least T_1, the number of triangles containing exactly one deleted vertex: the two surviving weights are at least one. In fact P knows whether those two vertices had zero, one, or two donor marks, with respective costs 1, 2, and 4.

Writing T_i for the number of old triangles meeting U in i vertices, kd/2=T_1+2T_2+3T_3 and e(U)=T_2+3T_3. Therefore T_1=kd/2−2e(U)+3T_3. The centered indicator 1_U−r·1 has squared norm k(1−r), so
```
2e(U) ≤ dkr + λk(1−r).
```
Substituting proves the bound. A positive move must satisfy r>(d/2−2λ)/(d−λ) whenever λ<d/4. This is substantially above d/(2n) for the family below. For parity, positive gain implies P<λk, so T_1<λk. As r≤1/2, the displayed bound also implies 3T_3<2λk. Thus T_1+T_3<(5/3)λk. So near the only possible scale the deleted set must be an approximately even word in the original triangle incidence code. This gives a separate structural target rather than searching all half-order surgeries.

## A Galilean parabola supplies genuine low-positive-spectrum hosts

Let p be an odd prime, G=F_p², S={(s,s²):s∈F_p}. Take three shores G, with edges between shores 0–1 and 1–2 at additive differences in S, and between 0–2 at differences in 2S. A triangle requires s_1+s_2=2s_3 as vectors in S, which forces s_1=s_2=s_3 by comparing coordinates; conversely every edge has that unique triangle. The graph is 2p-regular on 3p² vertices.

Fourier-transform on G. At a frequency (a,b), write g_j=Σ_(s∈F_p)e_p(j(as+bs²)). Each block is Hermitian of order three, zero diagonal, with upper entries g_1,g_2,g_1 (in positions 01,02,12). The trivial block has eigenvalues 2p,−p,−p. For b=0,a≠0 the block vanishes. For b≠0 each |g_j|=sqrt(p) for j=1,2 by completing the square and the elementary quadratic Gauss-sum magnitude. Hence its positive spectral edge is at most 2sqrt(p). More exactly, the only phase needed for the determinant is
```
g_1² conj(g_2) / p^(3/2) = ε_p χ(2b),
```
with ε_p=1 at p≡1 mod 4 and ε_p=i at p≡3 mod 4, χ the quadratic character. Only the real/imaginary distinction is needed; it follows also from conjugating the elementary Gauss sum and using χ(−1). At p≡3 mod4 the cubic block polynomial is x³−3px, and λ=sqrt(3p). At p≡1 mod4 the two signs occur, giving λ=2sqrt(p). Thus successful batches on these explicit boards would have to delete n/2−O(p^(3/2)) or more vertices and produce only O(p^(5/2)) odd triangle marks out of p³ triangles.

For p≥5 exact binary parity has only the shore-constant codewords with even total of the three constants. Indeed Fourier diagonalization over an algebraic closure of F₂ is valid because |G| is odd. For every (a,b)≠0 the parity equation across s∈S reads as a polynomial of degree ≤2 at the roots z_s=ζ_p^(as+bs²); there are at least three distinct z_s because the image of a nonconstant quadratic over F_p has size at least (p+1)/2. Thus all three nontrivial Fourier coefficients vanish. This exact code assertion does not provide the robust bound needed to exclude near-half batches; a stability estimate for its local test is an additional problem.

## Replay and archives

The replay checks one-page legality and gain in 1,000 disjoint batches per p=3,5,7,11. It is not used in the proof.
```js
function test(p) {
 const n=3*p*p, id=(i,x,y)=>((i*p+(x+p)%p)*p+(y+p)%p), T=[];
 const A=Array.from({length:n},()=>new Uint8Array(n));
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let s=0;s<p;s++){
  const q=s*s%p, t=[id(0,x,y),id(1,x+s,y+q),id(2,x+2*s,y+2*q)];
  T.push(t);
  for(let j=0;j<3;j++){const v=t[j],w=t[(j+1)%3];if(A[v][w])throw Error("duplicate page");A[v][w]=A[w][v]=1;}
 }
 for(let v=0;v<n;v++)for(let w=v+1;w<n;w++)if(A[v][w]){
  let c=0;for(let z=0;z<n;z++)c+=A[v][z]*A[w][z];if(c!==1)throw Error("book");
 }
 let state=1,lambda=p%4===3?Math.sqrt(3*p):2*Math.sqrt(p);
 const rnd=()=>((state=Math.imul(state,1664525)+1013904223|0)>>>0);
 for(let rep=0;rep<1000;rep++){
  const perm=Array.from({length:n},(_,i)=>i);
  for(let j=n-1;j>0;j--){const k=rnd()%(j+1);[perm[j],perm[k]]=[perm[k],perm[j]];}
  const k=1+rnd()%Math.floor(n/2),w=new Uint8Array(n).fill(1);
  for(let j=0;j<k;j++){w[perm[j]]=0;w[perm[j+k]]=2;}
  let direct=0,energy=0,charge=0,third=0;
  for(const t of T){if(t.every(v=>!w[v]))third++;for(let i=0;i<3;i++){
   const [x,y,z]=[t[i],t[(i+1)%3],t[(i+2)%3]];
   direct+=w[x]*w[y]*Number(w[z]>0);
   energy+=(w[x]-1)*(w[y]-1);
   charge+=w[x]*w[y]*Number(!w[z]);
  }}
  const gain=direct-3*T.length,r=k/n;
  if(gain!==energy-charge || gain>k*((2-r)*lambda+2*p*(r-0.5))-3*third+1e-8)throw Error("bound");
 }
 return [n, T.length,1000];
}
for(const p of [3,5,7,11])console.log(p,test(p));
```

- [Pythagorean hourglass and Paley census](https://github.com/eliottcassidy2000/math/blob/5df2594f127d4bda64fbdca4b0dfaab6d98a9d80/05-knowledge/results/pythagorean_hourglass_census_tower_20261025.md): the algebra distinguishes the active quadratic phase from raw coordinate counts.
- [Polarity-clone trades](https://github.com/eliottcassidy2000/math/blob/623850f3e27a96e30c75949d2fad16b762ad09c3/05-knowledge/results/conjectures_io_clone_splits_clique_witnesses_20261129/README.md): keeping the actual forbidden contact through cloning measures the charge, not just the gross gain.
- [Dyadic Gram prolongation](https://github.com/eliottcassidy2000/math/blob/6c648841fecabceaf54c4639dc56de002dfff7de/05-knowledge/results/shannon_dyadic_gram_exact_prolongation_two_hidden_digits_20261212.md): selecting the smaller sufficient observable, here the positive spectral edge plus the parity bill, avoids conflating a quadratic relaxation with the complete compatibility test.
