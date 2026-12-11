# Adjacent-edit rank survival has a discrete sine process in its middle

**Proved for the canonical shifted adjacent edit.** On an n-cycle apply the map sending 1 to 0 and fixing all other symbols, followed by an independent uniform output rotation at each step. Consider a plateau with k holes in the image, `1<=k<=n−2`, killed on the next rank loss. For a hole set H={x_1<...<x_k}, put
```text
h(H) = n^(−k/2) product_(i<j) 2 sin(pi (x_j−x_i)/n).
```
It is positive and rotation invariant. Conditional on surviving a long plateau:

- At its **last observation**, the absolute hole set has limiting mass proportional to h(H).
- Deep in its **middle**, with both the elapsed and remaining plateau lengths tending to infinity, the hole set has limiting mass exactly h(H)^2. This is a determinantal projection process with discrete sine kernel
```text
Pi(x,y) = (1/n) sum_(j=0)^(k−1) exp(2 pi i (j−(k−1)/2)(x−y)/n).
```
It is also the stationary distribution of the process conditioned never to lose that rank (the Doob transform). For two distinct sites at cyclic separation d this gives the exact bulk inclusion probability
```text
Pr(x,y are holes) = (k/n)^2 − [sin(pi k d/n)/(n sin(pi d/n))]^2.
```

For fixed k and large n the expected number of adjacent hole pairs in the middle is asymptotic to `pi² k²(k²−1)/(3n³)` for k≥2. With exactly two holes, adjacency has probability `2−2 cos(pi/n) ~ pi²/n²` at the endpoint, but `4 sin²(pi/n)/n ~ 4pi²/n³` in the middle. The conditioning changes the geometry by a factor of order n, although the rank and survival rate are the same.

## Directed exclusion reduction

For a function of hole shape (a rotation orbit), the killed kernel of the shifted edit agrees with
```text
K(H,J) = (k delta_(H,J) + number of legal clockwise single-hole moves H→J)/n.
```
Indeed each rotation of the incoming H that places a hole at 1 leaves the shape unchanged, and a rotation putting a hole at 0 with 1 occupied moves one hole clockwise. If both symbols are occupied rank drops. One can use the displayed kernel on **all labeled k-subsets** as a rotation-equivariant lift of the shape operator; it is not the literal unquotiented update. In the physical process, the independent output rotation makes the labeled hole set uniform over its orbit conditional on the orbit. The conditioning on rank loss and the event of reaching an orbit are rotation invariant. Consequently rotation-invariant limiting measures of the lift give the physical distributions as stated.

The clockwise-move graph is strongly connected. Its undirected graph is connected by adjacent exclusion swaps, and indegree equals outdegree (the two cyclic transition counts 01 and 10 agree). A finite balanced digraph with connected underlying graph is strongly connected by applying balance to a source strongly connected component in the condensation. The diagonal k/n then gives primitivity.

## Perron function and the two laws

Take the shift on C^n with wrap sign `(−1)^(k−1)`. Its infinitesimal exterior action is the sum of shifts on the k wedge factors, *not* the operation shifting all factors at once. Coincident factors vanish; on wrap the boundary sign cancels exactly the k−1 exchanges needed to reorder the wedge. This is the clockwise operator in K, up to the choice of representing matrices on rows versus columns. The shift diagonalizes by twisted Fourier modes; k distinct modes wedge to an orthonormal eigenbasis of the infinitesimal exterior action, with eigenvalue the sum of their shift eigenvalues. In particular K is normal.

Choose the consecutive frequencies `j-(k−1)/2`, for j=0,...,k−1. Their wedge coordinates are the Fourier Vandermonde. Factoring each difference into its phase and sine cancels all position-dependent phases against the centering, leaving precisely h up to one global unit phase. The eigenvalue is
`rho=(k+sin(k pi/n)/sin(pi/n))/n`.
Positivity and primitivity make it the Perron root, and normality makes h both the right and left Perron vector (under either move convention). Orthonormality of the Fourier columns gives `sum_H h(H)^2=1` by Cauchy–Binet. Thus `rho^(−t)K^t → h h^T`.

For an initial state H0 and total observed survival t, the endpoint law is proportional to `K^t(H0,J)`, while the law at time s is proportional to `K^s(H0,J)(K^(t−s)1)(J)`. The first converges to one power of h, the second to two. Equivalently the Doob kernel is `K(H,J)h(J)/(rho h(H))`. Its column balance with respect to h² follows from the left eigenvector equation. The same limits hold if one starts at full rank and conditions on rank at least n−k through the full time: arrange the killed chain by hole count. Its diagonal plateau roots `rho_j` are strictly increasing through j=k (the difference of the sine terms gives `n(rho_(j+1)−rho_j)=1+cos((j+1/2)pi/n)/cos(pi/(2n))>0` here); the zero-hole block is killed on the first edit. A drop is possible from an appropriate shape at each higher rank, which is reachable by irreducibility within the plateau. The unique dominant eigenvalue is therefore that of the k-hole block. Its left mass is supported there, and on that block its right function is h, giving the same endpoint and middle limits.

## Fourier projection and the loss ledger

If A contains the k normalized centered Fourier columns, h² is `|det A[H,:]|²`. Thus [Hough–Krishnapur–Peres–Virág, Lemma 21](https://projecteuclid.org/journals/probability-surveys/volume-3/issue-none/Determinantal-Processes-and-Independence/10.1214/154957806000000078.pdf#page=13) applies in counting measure; its orthogonality proof reduces lower inclusion probabilities to minors of AA*. The two-site formula is the 2-by-2 minor. Summing it over adjacent edges gives `[k²−(sin(k pi/n)/sin(pi/n))²]/n`; Taylor expansion for fixed k gives the stated asymptotic. At k=2 the endpoint probability follows by summing `sin(pi d/n)` over d=1,...,n−1, giving `cot(pi/(2n))`. The physical location of holes is retained here up to the random orientation-preserving uniform rotation; the kernel is expressed in a centered gauge, so its even-k antiperiodicity does not affect any site inclusion probability.

The [July tournament signed-partition session, THM-1875](https://github.com/eliottcassidy2000/math/commit/f806dda8de9ccd80a508973ceb5224d30ae098c3) used the *same* circular Vandermonde as a signed score enumerator. This work transfers the sine product to a Perron eigenfunction of a hole motion. It does not identify these hole sets with A000568 tournaments, inherit an extremum among nonadjacent edits, or assert a law for a Rule 30 discrepancy reader. The contemporaneous rank and entropy comparisons outside the adjacent edit do not determine this conditioned geometry.


## Number fluctuations on long arcs

The [concurrent Pfaffian calculation](https://github.com/eliottcassidy2000/math/commit/83669af94d47f3d1ac76cd2bb5cbd50b6ce1a5d3) independently gives the endpoint and stationary weights and evaluates the unsquared normalization. The projection gives a different consequence: at density `k/n` in any fixed compact subinterval of (0,1), the stationary hole count `X_L` in an arc of L consecutive sites, `L<=n/2`, obeys
```text
E[X_L] = L k/n,
Var(X_L) = (1/pi²) log L + O(1).
```
The bound is uniform in n,k,L under the density restriction. As L tends to infinity the centered count divided by its standard deviation converges to a standard Gaussian. This is the middle-plateau law (the Doob stationary law), not the endpoint law.

Indeed projection implies `Var(X_L)=sum_(x in arc, y outside arc) |Pi(x,y)|²`. For signed displacements d with `1<=d<=n/2` there are `min(L,d)` crossing pairs per sign; count the half-turn only once when n is even. The identity
`1/(n² sin²(pi d/n))=1/(pi² d²)+O(1/n²)`
is uniform over that range, so replacing the denominator costs O(L/n), and extending the resulting d-sum past n/2 costs O(L/n). The part d>L contributes O(1). The remainder is `(2/pi²) sum_(d<=L) sin²(pi(k/n)d)/d`; using the bounded partial geometric sums at a density away from 0 and 1 gives the displayed coefficient. Finally the projection-process count in the arc is a sum of independent Bernoulli variables with parameters the eigenvalues of the compressed kernel: expand its generating determinant `det(I+(z−1)Pi_arc)` in principal minors. The summands are bounded and their total variance tends to infinity, hence the ordinary triangular-array Lindeberg theorem applies.

## Replay

8,086 subset configurations in both Perron equations, 44,896 directed neighbor summands, and 2,634 one/two-site inclusion events checked numerically by direct enumeration for n=4,...,12. Also checks both endpoint and middle adjacency formulas at k=2. The proof uses exact Fourier algebra.

```js
const pi=Math.PI,mod=(x,n)=>(x%n+n)%n;
let configs=0,events=0,moves=0;
function near(a,b){if(Math.abs(a-b)>2e-9*Math.max(1,Math.abs(a),Math.abs(b)))throw Error([a,b])}
for(let n=4;n<=12;n++)for(let k=1;k<=n-2;k++){
 const N=1<<n,x=pi/n;
 const h=new Float64Array(N),p=Array.from({length:n},()=>new Float64Array(n));
 let norm=0,endpoint=0,endpointAdj=0,midAdj=0;
 for(let m=0;m<N;m++){
  const a=Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);if(a.length!==k)continue;
  let z=n**(-k/2), adj=0;
  for(let i=0;i<k;i++){
   for(let j=i+1;j<k;j++){z*=2*Math.sin(x*(a[j]-a[i]))}
   adj+=m>>((a[i]+1)%n)&1;
  }
  h[m]=z;norm+=z*z;endpoint+=z;endpointAdj+=z*adj;midAdj+=z*z*adj;
  for(const i of a)for(const j of a)p[i][j]+=z*z;
 }
 near(norm,1);if(k===2)near(endpointAdj/endpoint,2-2*Math.cos(x));
 near(midAdj,(k*k-(Math.sin(k*x)/Math.sin(x))**2)/n);
 const lam=k+Math.sin(k*x)/Math.sin(x);
 for(let m=0;m<N;m++)if(h[m]>0){
  let a=k*h[m],b=a;
  for(let i=0;i<n;i++)for(const s of [-1,1]){
   const j=mod(i+s,n);
   if((m>>i&1)&&!(m>>j&1)){
    const v=h[m^(1<<i)^(1<<j)];
    if(s>0)a+=v;else b+=v;
    moves++;
   }
  }
  near(a,lam*h[m]);near(b,lam*h[m]);configs++;
 }
 for(let i=0;i<n;i++)for(let j=i;j<n;j++){
   near(p[i][j],i===j?k/n:(k*k-(Math.sin(k*x*(j-i))/Math.sin(x*(j-i)))**2)/(n*n));
   events++;
 }
}
console.log({configs,events,moves});
```
