# Typical diamond cost in rational isogeny trees

December 12, 2026. [Nemenyi's exact metric](https://github.com/eliottcassidy2000/math/commit/14c8f713367479b83da4b11b3fb35ef2253891e1) writes the shortest number of diamond edits as half the sum of synchronous tree distances. [The marked-flag diameter](https://github.com/eliottcassidy2000/math/commit/4d7bd9c45078c0ee363d9dbbebedf8dbbc71e13c) is a worst-case result. Here the endpoints are fixed and the two rational factorizations are independently uniform. This is a comparison of local marked paths, not a global shtuka construction.

## Split apartment tube: an absolute Brownian bridge area

Fix the prime \(\ell\), finite tube radius \(e\), and two vertices (on or off the apartment). Write \(m\) for walk length, taken along the admissible parity, and \(D_m\) for the shortest edit count. A cell at one apartment station consists of its root and all side branches out to depth \(e\). Let \(A\) be its adjacency with **two added root loops**, counting the two distinct directions along the apartment. Write \(\lambda\) for its Perron eigenvalue and \(h\) for its positive unit Euclidean eigenvector. If \(h_o\) is the root coordinate, set
\[
\sigma^2=2h_o^2/\lambda .
\]
With \(\mathcal B\) a standard Brownian bridge on \([0,1]\),
\[
 \frac{D_m}{m^{3/2}}\ \Longrightarrow\
 \frac{\sigma}{\sqrt2}\int_0^1|\mathcal B(s)|\,ds,\qquad
 \mathbb E D_m\sim \frac{\sigma\sqrt\pi}{8}\,m^{3/2}.
\]
The mean constant is unchanged by any fixed change of endpoints. On the bare line \(\sigma=1\). At radius one the symmetric two-state matrix is \(\left[\begin{smallmatrix}2&\sqrt{\ell-1}\\\sqrt{\ell-1}&0\end{smallmatrix}\right]\); it gives \(\sigma=\ell^{-1/4}\). The first-passage tail constant \(a_e\) of the [split-tube delay calculation](https://github.com/eliottcassidy2000/math/commit/f73fd6fc0a3451c7e9d275e61f5738941655768b) satisfies \(a_e=1/\sigma\); the two measurements read the same normalizing derivative in inverse ways.

### Proof

Project each vertex to its apartment station. The absolute difference of the two projected positions differs from the tree distance by at most \(2e\), even when their stations coincide. Hence the total edit cost and half the projected absolute-difference area differ by at most \(em\).

The transitions that assign \(h_j/(\lambda h_i)\) to each individual lifted edge from type \(i\) to type \(j\) form a walk. At fixed endpoints each path of length \(m\) has weight \(\lambda^{-m}h_{\rm end}/h_{\rm start}\), so its bridge is exactly the uniform route law. Unconditioned, the projected position is a martingale: it moves one step left or right with probability \(1/\lambda\) each when the type is the root, and otherwise does not move. The internal type chain is finite and irreducible with stationary weights \(h_i^2\); its root has a self-transition. The bounded-increment martingale functional CLT therefore has variance \(2h_o^2/\lambda\), by the ergodic law for predictable squared increments.

For the bridge, the Fourier matrix is \(A(\theta)=A-2(1-\cos\theta)E_{oo}\), where \(E_{oo}\) has a single one in the root position. Near zero the simple top eigenvalue is \(\lambda-h_o^2\theta^2+O(\theta^4)\) and its projector tends to \(hh^{\mathsf T}\). Near \(\pi\) the matrix is the negative conjugate by depth signs of the perturbation near zero, and elsewhere its spectral radius is strictly less than \(\lambda\) by entrywise Perron comparison. Fourier inversion gives a uniform \(O(m^{-1/2})\) transition bound, and on reachable parities a local Gaussian limit with doubled coefficient (the two peaks add). In particular from type \(i\) to type \(j\) at displacement \(z=O(\sqrt m)\) the probability is asymptotic to \(2h_j^2(\sigma\sqrt{2\pi m})^{-1}\exp(-z^2/(2m\sigma^2))\), uniformly for \(z/\sqrt m\) in compact sets. The two peaks cancel on unreachable parities.

For times up to \((1-\delta)m\), conditioning multiplies path probabilities by the remaining transition probability divided by the total endpoint probability. The local Gaussian limit gives the Brownian-bridge density factor on that initial interval, with the terminal type mass canceling. The uniform upper bound controls the complement of compact scaled positions. For tightness on the full interval, the initial half has uniformly bounded density relative to the unconditioned chain, and so does the reversed final half by reversibility with weights \(h_i^2\) per lifted type. The same comparison and the \(L^2\) maximal inequality for the projected martingale bound the scaled maximum's second moment uniformly, giving uniform integrability of the rescaled cost. Two independent projected bridges differ by \(\sqrt2\,\sigma\,\mathcal B\). Finally
\[
\int_0^1 \mathbb E|\mathcal B(s)|\,ds
=\sqrt{2/\pi}\int_0^1\sqrt{s(1-s)}\,ds
=\sqrt{2\pi}/8 .
\]
The spectral argument is the lattice, period-two version of the Markov-additive local limit method; compare [Ferré, Hervé and Ledoux](https://www.numdam.org/item/AIHPB_2012__48_2_396_0/).

For the connection to first passage, eliminate the side blocks in \(\lambda I-A\) and put \(f(\lambda)=\lambda-(\ell-1)g(\lambda)\), where \(g\) is the diagonal resolvent at a side root (zero correction for radius zero). The dispersion relation is \(f(\lambda(\theta))=2\cos\theta\); differentiation gives \(f'(\lambda)=h_o^{-2}\). With \(z=\lambda^{-2}\), the squared discriminant in the delay calculation is \(P(z)=z[f(z^{-1/2})^2-4]\). Thus its coefficient obeys \(a_e^2=\lambda f'(\lambda)/2=\sigma^{-2}\).

## Point and edge cores: linear typical cost

A fixed finite nontrivial rational subtree \(G\) gives a qualitatively different law. Let \(h\) be its positive unit Perron eigenvector. On each bipartite color \(c\), let \(\pi_c(v)=2h_v^2\) for vertices of color \(c\), zero otherwise. The factor 2 is exact: the two squared-norm masses agree by the eigenvector equations and the symmetry of the cross-color block. For each undirected edge \(a\), write \(p_{a,c}\) for the \(\pi_c\)-mass on either one of its two sides.

Then
\[
 D_m/m\ \longrightarrow\
 \tfrac12\sum_a\{p_{a,0}(1-p_{a,0})+p_{a,1}(1-p_{a,1})\}
\]
in probability and in mean. Indeed, the two independent Perron walks give a finite pair chain whose two-step restriction to either synchronous color is irreducible and aperiodic; irreducibility follows by padding two paths with backtracks to a common even length. Its stationary pair laws there are independent draws from \(\pi_c\). Conditioning on the two terminal vertices has probability bounded away from zero along the admissible parity, so the ergodic law is retained under conditioning. In a tree the distance counts separated edges, giving the displayed formula. On a radius-one point ball, the limit is \(\ell/[2(\ell+1)]\); a bare edge has zero cost.

## Numerical check of the projected term

The weighted radial matrix for one cell uses \(2\) at the root and off-diagonals \(\sqrt{\ell-1},\sqrt\ell,\ldots\). In the computation below the root loops are replaced by the two actual axial moves. Exact in its finite-state formulas, the replay uses floating-point arithmetic to compare twelve finite-length means with the limiting constant. The off-axis cost differs by at most the accumulated mean depth shown in the output.

```js
function perron(l,e){
 const c=Array.from({length:e},(_,i)=>Math.sqrt(i?l:l-1));
 let v=Array(e+1).fill(1/Math.sqrt(e+1)),lambda;
 for(let k=0;k<5000;k++){
  const u=v.map((_,i)=>(i?c[i-1]*v[i-1]:2*v[0])+(i<e?c[i]*v[i+1]:0));
  lambda=Math.hypot(...u);v=u.map(x=>x/lambda);
 }
 return {v,lambda,c};
}
function mean(l,e,m){
 const {lambda,v,c}=perron(l,e),w=2*m+1;
 const q=Array.from({length:m+1},()=>new Float64Array(w*(e+1)));q[0][m]=1;
 for(let t=1;t<=m;t++){
  const a=q[t-1],b=q[t];
  for(let x=m-t;x<=m+t;x++){
   b[x]=((a[x-1]||0)+(a[x+1]||0)+(e?c[0]*a[w+x]:0))/lambda;
   for(let i=1;i<=e;i++)b[i*w+x]=(c[i-1]*a[(i-1)*w+x]+(i<e?c[i]*a[(i+1)*w+x]:0))/lambda;
  }
 }
 let ex=0,branch=0;
 for(let t=0;t<=m;t++){
  let n=0,charge=0,depth=0;
  for(let x=0;x<w;x++){
   let p=0;
   for(let i=0;i<=e;i++){const a=q[t][i*w+x]*q[m-t][i*w+x]/q[m][m];p+=a;depth+=i*a;}
   ex+=p*(x*n-charge); n+=p;charge+=p*x;
  }
  if(Math.abs(n-1)>1e-9)throw Error('normalization');
  branch+=depth;
 }
 return {projection:ex/m**1.5,positiveOffAxisUpper:branch,limit:Math.sqrt(2*v[0]**2/lambda)*Math.sqrt(Math.PI)/8};
}
const checks=[];
for(const [l,e] of [[2,0],[3,1],[5,2],[7,3]])for(const m of [100,200,400])checks.push({l,e,m,...mean(l,e,m)});
console.log(checks);
```
