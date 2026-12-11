# The homology and Bloch spectrum of periodic Rule 30 live wires

2026-12-11 · **PROVED** for nonempty doubly periodic live histories; the individual waves below are **FINITE-EXACT**. No assertion about periodicity, treewidth, or spectrum of the single-seed tower.

The [live-site planarity result](https://github.com/eliottcassidy2000/math/commit/8f6b8ee443f1495c26f0e0552db36f1af15ce0a2) differentiates the wires actually present in Rule 30 from the potential cone wiring. [The period-five honeycomb](https://github.com/eliottcassidy2000/math/commit/c870cba2801a3078e8ef815be2c0a4f98cab451b) and [the small-speed wave atlas](https://github.com/eliottcassidy2000/math/commit/597447e4f4925e728fc17140b595255a0186463f) give specific geometric examples. Here one invariant classifies every periodic live lift and determines whether its lowest spectral band disperses in one or two directions. In the two-dimensional case the determinant of its effective form is a ratio of two ordinary spanning-tree counts.

The connection to [archive session 268](../../00-navigation/S268.md) is methodological: a small state is composable only when the seam data it needs has survived. Here the unweighted quotient alone is not that state. The *deck displacement of each dart* recovers the infinite lift and its boundary twists. The cyclic ordering adds the surface dual but is not needed for the Laplacian. Dropping absolute coordinates loses the drawing and does not give tournament isoclasses.

## One plane or parallel strips

Use Rule 30 in convention f(l,c,r)=l XOR (c OR r). Keep every live vertex and each dependency edge with two live endpoints, independent of whether one input is Boolean-essential at that gate. The usual straight edges between consecutive time rows make a planar drawing: the two crossing diagonals would require a live 2×2 square, but upper 11 forces the lower-right output to 0. Fix any full-rank lattice Λ of spacetime translations of the entire bit history. Quotient the drawing by Λ to an embedded finite multigraph G on a torus. Dot products below use a chosen basis of Λ and its dual. The *voltage* of a closed quotient walk is the deck vector by which it fails to close in the plane.

**Dichotomy.** Either G is connected and cellular and its walk voltages generate all of Λ, or every quotient component has a primitive rank-one voltage group and all share the same unoriented direction. In the first case the plane lift is connected and contains finite subgraphs of unbounded treewidth. In the second every lifted component has bounded pathwidth (uniformly over the components of this fixed history and period lattice).

Every live output has a live predecessor, so repeating predecessors in a finite torus component produces a closed quotient walk with nonzero time displacement upstairs. No component has rank zero. Take a regular neighborhood of a component. If its torus homology image has rank two, the neighborhood has genus one: on a genus-zero surface the boundary classes generate, and have zero pairwise intersection. A handle pair in the genus-one neighborhood has intersection ±1 in the ambient torus, giving the full integral group, not a subgroup of finite index. If the neighborhood has b boundary curves then its Euler characteristic is −b. Its complement has Euler characteristic b; each component with b_i boundary curves has Euler characteristic ≤b_i with equality only for a disk. Thus the complement consists of disks, and it cannot contain another component with nonzero homology. This is a cellular embedding of the core graph. If no component has rank two, every neighborhood is planar, and its essential boundary curves are primitive, disjoint and parallel, also across neighborhoods. Those boundaries generate exactly the asserted rank-one groups.

To see the width consequence, pick a spanning tree in each quotient component. Its lifts give a finite fiber above a choice of deck coordinate, with edge jumps in the corresponding voltage subgroup. In rank one, the levels are integers and the jumps have bounded size; sliding a window of that size gives a bounded path decomposition. In rank two choose fixed walks from a root to its translates by two independent generators u,v. Translate those walks along all edges of an M×M abstract grid of marked roots. A lift vertex lies on at most a constant number of these walks: each position on a fixed walk determines at most one translating grid edge. A 2/3-balanced separator for the marked roots therefore gives a grid separator of at most a constant times its size, by deleting both endpoints of every hit walk. Fewer than M/3 grid deletions leave the union of untouched rows and columns connected, with more than 2M²/3 roots. The usual weighted balanced separator of a tree decomposition now forces treewidth Ω(M) in these finite subgraphs. For a forward wave, move any finite witness into positive time; its finite causal input window can also be copied into a finitely supported seed. This does not identify the behavior of the single-1 seed.

## The quadratic band and its dual tree identity

On a connected quotient component with n vertices, record the oriented edge e:a→b by w_e∈Z², where the chosen lift of a meets the translate w_e of the chosen lift of b. Reverse orientation negates w_e; multiple occurrences are retained. The combinatorial magnetic Laplacian at k∈R²/(2πZ²) has energy Σ_e |exp(i k·w_e) f(b)−f(a)|². Its lowest band is zero precisely when k kills every walk voltage, because the zero-energy section must parallel-transport around every walk. In particular its zero set is exactly one point in the plane case or one primitive circle in the strip case.

Let D be the symmetric matrix with quadratic form

    kᵀ D k = (1/n) min_phi Σ_e (k·w_e + phi(b)−phi(a))².

Then λ₀(k)=kᵀDk+O(|k|⁴) near zero. This is the finite corrector form of [effective mass for periodic graph Laplacians](https://arxiv.org/abs/1502.02989). For the short derivation, the constant normalized vector at zero is simple. Along a fixed direction, expand its normalized eigenvector at first order about that constant: the real correction costs an independent nonnegative sum of squared differences and can be zero; the imaginary correction yields exactly the minimization displayed above. Conversely using an arbitrary phase corrector in the Rayleigh quotient gives the matching bound. Analyticity at the simple eigenvalue and conjugation k↦−k give the even remainder. Changing chosen lifts adds a gradient to the real edge field, which the minimization removes.

In the plane case let K=nD and let G* denote the cellular dual. With edges unit weight,

    det K = τ(G*) / τ(G),

where τ counts ordinary undirected spanning trees, with parallel edges counted and loops ignored. To prove this, use the lattice of closed *integer* edge cochains. In one basis it consists of grounded primal coboundaries plus two cocycles with primitive integral periods on the two torus generators: any closed integral cochain with zero periods is a vertex gradient with integral values. The Gram determinant of this basis is τ(G)·det K by the matrix-tree theorem and the Schur complement. Alternatively the same lattice is the integral flow lattice of the dual, whose squared covolume is τ(G*) (see [Bacher–de la Harpe–Nagnibeda](https://numdam.org/item/10.24033/bsmf.2303/)). All normalizations refer to primitive deck coordinates; do not substitute an arbitrarily scaled Euclidean axis for one of the integer periods.

## Exact wave comparisons

For velocity v to the left, spatial period p, use moving labels y=x+vt. A live phase a in the residue word connects to a+v+d mod p for d=−1,0,1 if that phase is live. Its voltage is (⌊(a+v+d)/p⌋,1). In these coordinates the descending-to-zero spectral gaps on the M×M *deck* torus are 4π²q*/M²+O(M⁻⁴) for the plane rows, where q*=min_{m∈Z², m≠0} mᵀDm. Indeed sample the magnetic torus at k∈(2π/M)Z², and use the positive definite form and isolated zero to confine the minimizing integer vector to a bounded set. All other bands are separated at zero. This is a square cover in deck coordinates, not a claim of equal Euclidean lengths.

| Left velocity / spatial period | (D₁₁,D₁₂,D₂₂) | Type | (τ(G),τ(G*)) | q* and representative slow direction |
|---|---|---|---|---|
| 2/2 | (1,1,1) | strip | — | — |
| 2/5 | (1/5,7/15,6/5) | plane | (5,1) | 2/15 at (−2,1) |
| 3/15 | (1/24,5/24,25/24) | strip | — | — |
| 4/12 | (1/12,1/4,3/4) | strip | — | — |
| 4/17 | (71/1260,79/315,359/315) | plane | (140,15) | 11/315 at (−4,1) |
| 5/63 | (255/52864,2515/39648,16685/19824) | plane | (713664,26400) | 255/52864 at (1,0) |

In the first two plane examples the slowest mode is oblique; in the period-63 example it lies on a deck axis. Completing the square in the first coordinate leaves residual coefficients 1/9 and 5/213 in the first two plane examples, ruling out |m₂|≥2. For the third, the residual coefficient already exceeds D₁₁, so only m₂=0 can minimize.

**Next question.** Which primitive strip slopes, or which shortest Bloch directions in the plane case, can appear as the travel speed grows? Rank alone cannot predict a slow direction.

## Exact replays

Each block is the body of a standalone JavaScript function. The first checks the wave equation on the full period and solves the grounded corrector system in rationals. The second separately traces the local cyclic ordering in the physical drawing and computes both Kirchhoff minors using integer elimination, without inferring the dual count from det K.

```js
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("singular");const d=gcd(a,b)*(b<0n?-1n:1n);return [a/d,b/d];};
const add=([a,b],[c,d])=>Q(a*d+c*b,b*d), neg=([a,b])=>[-a,b], sub=(a,b)=>add(a,neg(b));
const mul=([a,b],[c,d])=>Q(a*c,b*d), div=([a,b],[c,d])=>Q(a*d,b*c);
const show=([a,b])=>b===1n?String(a):a+"/"+b;
const zeros=n=>Array.from({length:n},()=>Q(0));
function waveTensor(word,v) {
  const A=[...word].map(Number),p=A.length,at=i=>A[((i%p)+p)%p];
  if(A.some((_,i)=>(at(i-1)^(at(i)|at(i+1)))!==at(i+v))) throw Error("not a wave");
  const ids=new Map(A.flatMap((b,a)=>b?[a]:[]).map((a,i)=>[a,i])), n=ids.size, E=[];
  for(const [a,i] of ids)for(let d=-1;d<=1;d++){
    const z=a+v+d,j=ids.get(z%p);
    if(j!==undefined)E.push([i,j,Math.floor(z/p),1]);
  }
  const L=Array.from({length:n},()=>zeros(n+2));
  const addQ=(i,j,k)=>{L[i][j]=add(L[i][j],Q(k));};
  for(const [i,j,w,t] of E) {
    addQ(i,i,1);addQ(j,j,1);addQ(i,j,-1);addQ(j,i,-1);
    addQ(i,n,w);addQ(j,n,-w);addQ(i,n+1,t);addQ(j,n+1,-t);
  }
  for(let k=1;k<n;k++)for(let i=k+1;i<n;i++){
    const r=div(L[i][k],L[k][k]);
    for(let j=k;j<n+2;j++)L[i][j]=sub(L[i][j],mul(r,L[k][j]));
  }
  const phi=[zeros(n),zeros(n)];
  for(let z=0;z<2;z++)for(let i=n-1;i>=1;i--){
    let s=L[i][n+z];for(let j=i+1;j<n;j++)s=sub(s,mul(phi[z][j],L[i][j]));
    phi[z][i]=div(s,L[i][i]);
  }
  let D=zeros(3);
  for(const [i,j,w,t] of E){
    const a=add(Q(w),sub(phi[0][j],phi[0][i])), b=add(Q(t),sub(phi[1][j],phi[1][i]));
    [mul(a,a),mul(a,b),mul(b,b)].forEach((x,k)=>{D[k]=add(D[k],x);});
  }
  D=D.map(x=>div(x,Q(n)));
  return {v,p,n,edges:E.length,D:D.map(show),det:show(sub(mul(D[0],D[2]),mul(D[1],D[1])))};
}
return [[2,"01"],[2,"11100"],[3,"101101001111000"],[4,"100111110000"],
 [4,"10110010111010001"],[5,"100011101100010101101010010111101000011001101110010011111100000"]].map(([v,w])=>waveTensor(w,v));
```

```js
function treeCount(n,E){
  if(n===0)throw Error("missing graph");
  const A=Array.from({length:n-1},()=>Array(n-1).fill(0n));
  for(const [a,b] of E)if(a!==b){
    if(a<n-1)A[a][a]++;
    if(b<n-1)A[b][b]++;
    if(a<n-1&&b<n-1){A[a][b]--;A[b][a]--;}
  }
  if(n===1)return 1n;
  let den=1n;
  for(let i=0;i<n-2;i++){
    const p=A[i][i]; if(!p)return 0n;
    for(let j=i+1;j<n-1;j++)for(let k=i+1;k<n-1;k++)A[j][k]=(p*A[j][k]-A[j][i]*A[i][k])/den;
    den=p;
  }
  return A.at(-1).at(-1);
}
function embeddedCounts(v,w){
  const p=w.length,ix=new Map([...w].flatMap((b,a)=>b==="1"?[a]:[]).map((a,i)=>[a,i]));
  const n=ix.size,E=[],at=Array.from({length:n},()=>[]);
  for(const [a,i] of ix)for(let d=-1;d<=1;d++){
    const z=a+v+d,j=ix.get(z%p);
    if(j!==undefined){at[i].push([1-d,2*E.length]);at[j].push([4-d,2*E.length+1]);E.push([i,j,Math.floor(z/p),1]);}
  }
  const sigma=[];
  at.forEach(A=>{A.sort((a,b)=>a[0]-b[0]);A.forEach(([_,x],i)=>{sigma[x]=A[(i+1)%A.length][1]});});
  const F=[],Vs=[];
  for(let d=0;d<sigma.length;d++)if(F[d]===undefined){
    let z=d,x=0,y=0;
    do{F[z]=Vs.length;const f=1-2*(z%2);x+=f*E[z>>1][2];y+=f;z=sigma[z^1];}while(z!==d);
    Vs.push([x,y]);
  }
  if(Vs.some(([x,y])=>x||y)||Vs.length!==E.length-n)throw Error("not cellular torus");
  const dual=E.map((_,i)=>[F[2*i],F[2*i+1]]);
  return {v,p,faces:Vs.length,tau:String(treeCount(n,E)),dualTau:String(treeCount(Vs.length,dual))};
}
return [[2,"11100"],[4,"10110010111010001"],[5,"100011101100010101101010010111101000011001101110010011111100000"]].map(([v,w])=>embeddedCounts(v,w));
```
