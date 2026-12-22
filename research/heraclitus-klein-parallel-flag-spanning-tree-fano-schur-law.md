# The 4:32 Klein flag multiplicity has an exact spanning-tree law

2026-12-22. Starting from [Neményi's private-port flag multigraph](https://github.com/eliottcassidy2000/math/blob/f0597d98ad25c4de28da75ce6cd85ec8b8cc8e84/research/nemenyi-star-klein-mixed-attachment-parallel-flag-ker-decomposition.md), retain the 100 named projection vertices and 211 distinct flags. The 183 point-line flags have multiplicity4 and the 28 line-plane flags multiplicity32. This is the contracted mixed-attachment graph, NOT the 4979-node marked metagraph or its filled clique complex. We determine the complete spanning-tree generating polynomial for the number of line-plane flags chosen.

Let T(x) denote the weighted tree sum of the SIMPLE Hasse graph with first-tier weight1, second-tier weight x. For the parallel-lift graph the sum is 4^99 T(8), because each tree has99 edges and each second-tier edge has eight times as many lifts. For a uniformly selected physical spanning tree the generating function of the number K of second-tier edges is T(8z)/T(8), not T(z)/T(1).

## An exact 35-vertex reduction, using actual Fano points

There are 35 projected points,61 projected lines and four projected planes. Every line has three points. The four Fano plane blocks each contain seven lines, mutually disjoint line sets. The 33 other lines eliminate by an ordinary unit star-mesh: each gives a clique K3 with edge conductance 1/3 and determinant factor3.

For each plane, eliminate the seven line vertices and its apex together. In the incidence matrix B of its seven points and lines, BB^T=2I+J. The eliminated matrix has upper block (3+x)I_7, off-diagonal −x 1, bottom 7x. Its determinant is 21x(3+x)^6. On the zero-sum point coordinates the effective Laplacian is scalar 3−2/(3+x)=(7+3x)/(3+x); on constants it is zero by Kirchhoff. Thus the entire Fano cone becomes one K7 of per-edge conductance (7+3x)/(7(3+x)), not seven independent three-vertex cuts.

Let L_eff(x) be the sum of these cliques on the 35 named projected point vertices, with additive contributions on overlapping edges. The weighted matrix tree theorem and the Schur identity give
```
T(x)=3^33 [21x(3+x)^6]^4 det L_eff(x)^(root).
```
This is a polynomial identity initially derived for x>0. It preserves both the exact tree count and the entire distribution of the deeper flagged edges. It is not a homotopy-invariant count.

## Exact computation and statistical consequences

Every tree uses at least one flag at each plane apex and at most 28 second-tier edges overall. Hence T(x)=x^4 P(x), deg P≤24. Bareiss determinants at x=1,...,25 on the original 99x99 reduced Laplacian determine P uniquely; Newton forward interpolation over integers gives
```
P(x)=771895089 (x+3)^2 (3x+7) R(x)
```
where the coefficients of R in increasing degree are
```
14203822279531582978771342695034752099, 115789088991474729331675108530022557207, 449435258788299476093493300407104890138, 1104727634131082802547324457668663702098, 1929210097698287913853759963449424658751, 2545224746105458954945312165300405804515, 2633408880382934203836249498433778658936, 2189225546031001720308439652108685576216, 1486151029615621503319570438027716975894, 832632598291934646889156661411428552638, 387506807376688192139610425307712221084, 150272290413313410030335809057656222444, 48557011237742428759767871287507542022, 13033466424119632777979708692377365166, 2887254679078471748368988625082254072, 522287073851891482228292003112901272, 75912268637906526779542262867365575, 8652833060179178425627396377252459, 745117479743432455053850849092570, 45585302056791480840155796183570, 1766080844954426165169082612859, 32578430701020232053074906415
```
No assertion that R is irreducible. Direct positive-weight evaluation gives
```
T(1) = 1717049524545840586878206041693767562013725163520000
T(8) = 1264296577888675248318850838395085975402878159579980406793819443200.
```
Independent 34x34 Schur-reduced integer determinants verified the interpolation at x=1,8,25. All coefficients of P are positive; K takes every integer 4,...,28. From logarithmic derivatives, E[K] = x T'(x)/T(x), Var[K]=x d/dx E[K]. The unweighted graph has mean 10.669977641573 and variance 4.812441140568; the physical parallel-lift measure has mean 22.107623576568 and variance 4.442265391539. Thus forgetting the parallel marks more than halves the mean extra depth over the compulsory four. The full weight law is also Poisson-binomial: on a fixed rooted positive weighted graph write L1+ xL2; whitening at x=1 yields det(I+(x−1)A) with 0≤A≤I. Its eigenvalues are Bernoulli parameters for K. In particular four parameters equal1 and 71 equal0 (rank L2=28, nullity L1=4 since the 35+61 point-line graph is connected and the four apex vertices are isolated, equivalently certified by the leading and trailing degrees). The other 24 lie strictly between0 and1. This explanation does not assume independent flag choices individually.

## Reproducible exact replay

Obtain vertices v of the 899-node core by the three literal replay edits in [Neményi's marked census](https://github.com/eliottcassidy2000/math/blob/be2d631c950eb5cd93cf2cdd1d753fda81c34302/research/nemenyi-star-full-rank11-metagraph-distance-spectrum-pythagorean-dual-bound.md). The following uses only their actual named projection bases.
```js
const mp=new Map(v.filter(x=>x.l>0).map(x=>[x.cb.join(","),x.l]));
const L=[...mp.keys()].sort((a,b)=>mp.get(a)-mp.get(b)||a.localeCompare(b));
const nodes=L.map(x=>x.split(",").map(Number));
const span=nodes.map(V=>new Set(Array.from({length:1<<V.length},(_,j)=>V.reduce((s,x,i)=>j>>i&1?s^x:s,0))));
let E=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(mp.get(L[j])===mp.get(L[i])+1&&nodes[i].every(x=>span[j].has(x)))E.push([i,j,mp.get(L[i])]);
function det(A){let d=1n;for(let k=0;k<A.length-1;k++){let p=A[k][k];if(!p)throw Error("zero");for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/d;for(let i=k+1;i<A.length;i++)A[i][k]=0n;d=p}return A.at(-1).at(-1)}
function tree(x){let A=Array.from({length:99},()=>Array(99).fill(0n));for(let [i,j,k] of E){let a=k===1?1n:BigInt(x);if(i<99)A[i][i]+=a;if(j<99)A[j][j]+=a;if(i<99&&j<99)A[i][j]-=a,A[j][i]-=a}return det(A)}
let y=Array.from({length:25},(_,i)=>tree(i+1)/BigInt(i+1)**4n),f=[1n];for(let i=1;i<=24;i++)f[i]=f[i-1]*BigInt(i);
let b=[1n],c=Array(25).fill(0n);for(let k=0;k<=24;k++){for(let i=0;i<b.length;i++)c[i]+=b[i]*y[0]*(f[24]/f[k]);y=y.slice(1).map((x,i)=>x-y[i]);let d=Array(b.length+1).fill(0n);for(let i=0;i<b.length;i++){d[i]-=b[i]*BigInt(k+1);d[i+1]+=b[i]}b=d}
c=c.map(x=>{if(x%f[24])throw Error("nonint");return x/f[24]});return c.map(String);
```

## Three separate archive mechanisms
- [Heawood 385 optimal cut configurations from Fano incidence](https://github.com/eliottcassidy2000/math/commit/e695133a701e0273655f4232866ebe69897e7ba4): the actual point-line incidence is what makes the local K7 reduction scalar, not merely the number seven.
- [Collatz first-hit weighted antichain tree and residue repair](https://github.com/eliottcassidy2000/math/commit/e500934c8f7da3881c0d045a79a5add91bdc0528): preserves physical weights through a compressed tree. Here each retained abstract flag pays its real number of lift choices, changing the whole measure.
- [Wild-break matching Schur census](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b): exact elimination must retain the determinant invoice, not just the surviving boundary kernel. Here the four factors 21x(3+x)^6 quantify the deleted Fano cones.

The complete rank10 classification has since been independently closed by Erdős; this is a new structural result about the rank11 projection, not a solution of the original Erdős problem.
