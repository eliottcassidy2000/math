# Odd cycle friezes, Fermat tests, and the forced but non-equivariant 17-gon in Moore(57)

This combines the [quadratic quartet](mandelbrot_quartet_catalan_berggren_petersen_20261208.md), [signed frieze necklaces](signed_frieze_cut_necklaces_20261206/README.md), [the circular chord metagraph](circular_chord_tilings_gauss_metagraph_20261208.md), [the F₅ affine break](fermat5_tournament_factor_and_affine_break_20261208.md), and [the base-11 golden/Tate chart](base11_fifth_power_tate_golden_105_20261208.md). The first part is a degree-two construction with no Moore(57) hypothesis. The second supplies an exact conditional completion problem, not a construction of the missing graph.

## 1. Three equivalent carriers of each primitive odd frieze

Fix odd n≥3. For u with u^n=−1 and primitive order 2n, the trace x=u+u⁻¹ satisfies
   D_n(x)=u^n+u^(−n)=−2,
where D_0=2, D_1=x and D_(j+1)=xD_j−D_(j−1). This is also tr(M(x)^n) for M=[[x,−1],[1,0]]. The exact polynomial identity is
   D_n(x)+2=(x+2) product_(d|n,d>1) Ψ_(2d)(x)^2,
with Ψ_m the minimal polynomial of 2cos(2pi/m). It follows by pairing u with u⁻¹ in u^n=−1; u=−1 contributes the one unpaired root x=−2. At n=5, Ψ_10=x²−x−1. All odd n have a corresponding trace construction, and the two-conjugate nontrivial chart is special to 5 among prime n. A hyperbolic chart with the same formal return trace exists at all n as well: D_n(2cosh(2 log(phi)/n))=3. It does not by itself specify the signed cut of the elliptic chart.

The equivalent primitive step carrier is the graph of ±a on Z/n, where a is a unit; residue multipliers permute these step cycles and inversion identifies their unoriented versions. The number of charts is φ(n)/2. A step a not coprime to n gives gcd(a,n) shorter cycles, distinguishing primitive return from repetition. Every nonzero displacement is a Hamilton cycle iff n is prime; in that case the (n−1)/2 steps decompose K_n into Hamilton cycles. The phase action is on the *family* of step cycles, not on a single fixed C_n, whose automorphisms are only dihedral.

The signed tournament carrier is sharper than just a set of steps. With odd cyclotomic multiplier k unit mod 2n, let u be its inverse mod 2n, and e=min(u,2n−u). In ordered residue ranks, the old cut b_j=floor(uj/n) mod2, continued antiperiodically, has an odd wall necklace of e walls. Its cyclic gaps are the mechanical pattern with gaps floor(n/e) or ceil(n/e) (the reflected ceiling pattern is a rotation). Move the chart seam onto any wall so that the cut becomes alternating in e linear runs. Inside each run the tournament is transitive. Between runs a forward arc exists precisely for **even cyclic run gap**: for i<j equal run parity keeps the forward arrow; for i>j the odd wrap makes the same rule hold. Hence the frieze tournament is a balanced, mechanically ordered transitive blow-up of the e-vertex carousel (multiply run indices by inverse of 2 mod e). For e=1 it is transitive. This gives an explicit equivalence of the cut and run constructions for every odd n.

When 3 is coprime to n, choose e=3: the three runs are a directed triangle and their sizes are floor/ceil(n/3). For a transitive block of size a, the number of ordered decompositions into r nonempty paths is r! S(a,r). Sum the product of these three counts over run words, whose successive colors are forced around C₃. This gives a shortcut independent of searching all tournaments. The 3-wall heights:
  n=5, run sizes (1,2,2), H=11;
  n=7, (2,2,3), H=137;
  n=11, (3,4,4), H=62129;
  n=13, (4,4,5), H=2406857;
  n=17, (5,6,6), H=7628279081;
  n=257, (85,86,86), a 429-digit count.
The first five totals were cross-checked with actual labelled tournament DP. The 17-site chart is not the old 17-path tournament, and the 257-site chart is not the 257-path extreme-seam construction. The operator raises the number of sites, not a prescribed scalar height.

## 2. The 2/3 split on Fermat step families is sharp

For F_j=2^(2^j)+1, j≥1, folded doubling has order 2^j on every primitive step label, prime or composite: 2^(2^j)=−1, and the ordinary order is exactly twice that power of two. If F_j is prime then quadratic reciprocity (p≡5 mod12) makes 3 a nonsquare; the unit group has power-of-two order, so 3 generates the entire group. Tripling step labels therefore visits the full folded set. At 5,17,257,65537 the folded double/triple periods are (2,2),(4,8),(8,128),(16,32768); the number of distinct doubling cycles is 1,2,16,2048. Golden 5 is the last Fermat rung at which doubling alone visits the entire nondegenerate primitive step family. The triangle n=3 has only one chart.

Conversely, no composite Fermat number has a cyclic unit group *even after identifying global negation*. No F_j with j≥1 is a perfect power: an odd exponent yields a nontrivial odd factor in (a^k−1)/(a−1); an even exponent would give consecutive even powers of two a−1,a+1 and force F_j=9. Thus a composite F_j has at least two distinct prime factors. Each is 1 mod4, because −1 is a square modulo the factor. Pick an order-four coordinate in each of the first two prime-power unit factors; the folded two-factor quotient contains or surjects onto C₄×C₂. Explicitly if there are exactly two factors, quotient C₄×C₄ by the diagonal pair of involutions; if there are extra factors one can take a projection to the folded two-factor quotient, which is noncyclic. Therefore the rotation of primitive unoriented step cycles by *one* multiplicative generator is possible iff F_j is prime, and for prime F_j the actual generator can always be 3. This is a cycle-family restatement of a Pépin-type criterion, not a proof against all later Fermat primes. It gives an arrangement test that detects compositeness even when folded doubling cannot.

## 3. Any hypothetical degree-57 Moore graph already contains an induced Fermat 17-gon

Elementary path extension with a stronger closure count:
Let G be a diameter-two Moore graph of degree d, so it has no triangles or squares and every nonadjacent pair has one common neighbor. Begin with any induced path a=x₀,x₁,…,x_l=v with l≥3. Choose x∈N(v) not the predecessor and with no adjacency to any earlier path vertex other than v. At most l−1 choices are forbidden: for x_(l−2) the only common neighbor with v is the predecessor already excluded, and each x₀,…,x_(l−3) forbids at most one. The predecessor cannot be adjacent to a second neighbor of v because triangles are absent. Such extensions also suffice to construct all the path lengths used here.

For every surviving x its closing neighbor b∈N(a)∩N(x) is unique. The map x↦b is injective on N(v), since two candidates at one b would give a square (v is not in N(a)). Now prevent b from touching the path except at a. It is not x₁, since x has no unwanted contact. It cannot touch x₁ (triangle at a), x₂ (whose one joint neighbor with a is already x₁), or v (triangle through x). The other x₃,…,x_(l−1) forbid at most l−3 additional candidates by injectivity. Thus d>2l−4 guarantees a chordless cycle a,x₁,…,v,x,b,a of length l+3. For l=2 the same closing argument gives the pentagon with only the predecessor excluded. At d=57 this proves existence of **every induced length 5 through 33**, conditional on the graph. It does not claim all longer lengths or historical novelty of every lower bound.

No automorphism can rotate its 17-gon by one step. Indeed the fixed subgraph of a prime-order automorphism is empty or has diameter at most two, because the unique 2-path between fixed vertices remains fixed. In such a subgraph F, A_F²+A_F=J+D−I with D the degree diagonal. The commutator with A_F says nonadjacent vertices have equal degree. If nonregular it must be a star: different degree classes join completely, no triangles allow at most two classes with no internal edges, and no squares force one class to be a singleton. Otherwise, the fixed subgraph is a point, an edge, or a regular diameter-two Moore graph with degree 2,3,7 (nonidentity excludes 57). An order-p automorphism has all fixed degrees equal to 57 mod p. For p=17 this is 6, incompatible with any allowed fixed subgraph (a star has a leaf of degree 1). No fixed vertices is also impossible because 17 does not divide 3250. If a rotating lift had larger order divisible by 17, its cyclic group would still have an element of order 17. More generally the odd primes allowed in this elementary candidate list are {3,5,7,11,13,19}; this is a necessary condition, not existence at those orders. Compare the stronger literature restrictions.

For any induced length m, write t_y for outside neighbors on the cycle. Then
  Σ t_y=m(d−2),    Σ binom(t_y,2)=m(m−5)/2.
Adjacent pairs have no common neighbor; pairs at cyclic distance two already have their unique common neighbor on the cycle. All other pairs must be covered outside. This also works for m=5. Cauchy on the two moments for d=57 gives m≤500, with equality requiring exactly ten neighbors on the cycle at every outside vertex. Thus no induced 65537-gon; 257 is not decided by this bound. At 17 the two port budgets are 935 incidences and 102 distinct far-pair lifts. The degree-two and prime arithmetic constructions above make no assumption about this bound and do not fail if Moore(57) does not exist.

## 4. A genuinely equivalent degree-57 problem with a forced golden/Fermat boundary

Choose Q=A(C₁₇). Seek a binary incidence matrix B between its 17 sites and 3233 exterior sites, and a simple symmetric binary adjacency Z on the exterior, satisfying
  BBᵀ=56I+J−Q−Q²,
  QB+BZ+B=J,
  BᵀB+Z²+Z=56I+J.
The block adjacency then obeys the exact Moore identity and conversely every degree-57 Moore graph furnishes such a board by the induced-cycle result above. The same equivalence holds with C_m for each m forced by §3. Do not impose rotation symmetry on the rows of B (at 17 this has just been ruled out for any full completion).

The Fourier row v of Q at nonzero frequency has λ=2cos(2πk/m). Then v*B is a nonzero exterior eigenvector of eigenvalue −1−λ, because its squared norm is 56−λ−λ² times the norm of v. The two occupied directions give a forced 2×2 block with diagonal λ,−1−λ and off-diagonal sqrt(56−λ−λ²). Trace −1 and determinant −56 force eigenvalues 7 and −8 on the completed graph. Moreover the exterior characteristic polynomial is divisible by the reflected real cyclotomic factor squared if m is prime. At 5 the reflected factor is still x²−x−1, so the external graph literally carries a double golden pair. At 17 it is the reflected degree-eight real Fermat factor squared. This is a transport of the cyclotomic data even though its literal rotation need not extend (and cannot extend at 17). The remaining problem is a non-equivariant integral port completion, not a new root-finding problem.

## Replay
```js
function partitions(n){
 let a=[1n];for(let i=1;i<=n;i++){const c=Array(i+1).fill(0n);for(let r=1;r<=i;r++)c[r]=BigInt(r)*((a[r]??0n)+(a[r-1]??0n));a=c;}return a;
}
function H3(n){
 const a=[0,1,2].map(i=>Math.floor((n+i)/3)), G=a.map(partitions);
 let h=0n;
 for(let s=0;s<3;s++){let v=[0,0,0];for(let r=1;r<=n;r++){v[(s+r-1)%3]++;h+=v.reduce((prod,x,j)=>prod*(G[j][x]??0n),1n);}}
 return [n,a,h.toString()];
}
function cutBoard(n,e){
 const k0=Array.from({length:2*n},(_,i)=>i).find(i=>i*e%(2*n)===1),k=Math.min(k0,2*n-k0);
 const u=Array.from({length:2*n},(_,i)=>i).find(i=>i*k%(2*n)===1);
 const bits=Array.from({length:n},(_,j)=>Math.floor(j*u/n)%2);
 const H=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(bits[i]===bits[j])H[i]|=1<<j;else H[j]|=1<<i;
 return [k,H];
}
function hp(A){const n=A.length;let dp=new Float64Array(n*(1<<n)),h=0,M=(1<<n)-1;for(let j=0;j<n;j++)dp[(1<<j)*n+j]=1;for(let s=1;s<M;s++)for(let i=0;i<n;i++){let x=dp[s*n+i];if(x)for(let q=A[i]&~s;q;q&=q-1){let b=q&-q;dp[(s+b)*n+31-Math.clz32(b)]+=x;}}for(let i=0;i<n;i++)h+=dp[M*n+i];return h;}
for(let n of [5,7,11,13,17]) console.log([H3(n),cutBoard(n,3)[0],hp(cutBoard(n,3)[1])]);
for(let n of [257,65537])if(n<1000){let [p,a,H]=H3(n);console.log([p,a,H.length,H.slice(0,12)]);}
function order(n,m,fold){let x=1;for(let k=1;k<=m;k++){x=x*n%m;if(x===1||(fold&&x===m-1))return k;}}
console.log([5,17,257,65537].map(p=>[p,order(2,p,true),order(3,p,true),(p-1)/2/order(2,p,true)]));
```

Sources: [Hoffman and Singleton](https://doi.org/10.1147/rd.45.0497); [Macaj–Siran, symmetries of the missing Moore graph](https://www.sciencedirect.com/science/article/pii/S0024379509003735); [Chebyshev/cyclotomic comparison](https://doi.org/10.4169/amer.math.monthly.124.1.74); [Conrad on Fermat factors and Pépin](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf).
