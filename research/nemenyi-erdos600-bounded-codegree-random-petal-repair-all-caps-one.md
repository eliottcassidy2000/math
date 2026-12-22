# Erdős #600: bounded-codegree cap-one hosts, random petal repair and cubic-root gap

2026-12-22. Extends [the rooted codegree-three repair](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/research/hardy-erdos600-codegree-three-subcubic-repair-20261213.md), [moderate-cover and cluster bound](https://github.com/eliottcassidy2000/math/blob/b095e45cd9f2fac91dee23c89973483853c8a9f7/research/nemenyi-erdos600-cluster-cover-two-thirds-gap-bounded-codegree.md), and [Gauss's zero-fork transversal](https://github.com/eliottcassidy2000/math/blob/9828fb8dc836a105abd10c5d7d21c41c3ad5be04/research/gauss-erdos600-bounded-augmentation-transversal-and-codegree-dichotomy.md).

Let G be any cap-one graph (each edge in exactly one triangle), with m edges, max degree Delta and all nonedge codegrees <=D for a FIXED integer D>=3. Set g=F_2(n)-m. **Theorem: Delta=O_D(g+1), and g=Omega_D(m^(1/3)) as m grows**, without a degree-ratio assumption. This improves the codegree-three fourth-root sector and extends to every fixed D. D=2 has the stronger previous two-thirds-power gain. This does not rule out the high, growing-codegree extremizers.

## 1. Degree comparability from the moderate cover itself

The low-codegree repair theorem gives X of size <=6g covering all missing pairs with one or two common neighbors. For an old edge wx with x outside X let w' be its unique mate. Every y in N(w) outside X other than x,w' is nonadjacent to x, shares w, and has >=3 common neighbors with x. At least two of these are in N(x) other than w,w': w' cannot be a page of xy since then ww' would have a second page. Each such residual u is nonadjacent to w (the neighborhood of x is a matching), and at most D-1 candidates y use u, since x is already a common neighbor of w,u. Thus
```
2(d(w)-2-|X|) <= (D-1)(d(x)-2).
```
This is valid even if w or u lies in X.

Assume Delta large and g<Delta/(100D^2), since otherwise the claimed degree bound is immediate. Choose x outside X adjacent to a maximum-degree vertex. The inequality gives d(x)>=Delta/D for sufficiently large Delta. Applying it again with w=x gives d(u)>=Delta/D^2 for each u in N(x) outside X. There are at least Delta/(2D) such u. Consequently the total number of nonadjacent length-two walks starting from x, sum_(u in N(x))(d(u)-2), is Omega_D(Delta^2). Excluding y in X loses at most D|X| walks. Every remaining y has codegree c(x,y) in {3,...,D}. Pick one common value c whose set Y_c has size >= beta Delta^2, beta=1/(8D^5), for all sufficiently large Delta. This follows by the displayed degree bounds and pigeonholing first over at most D walks per y, then over at most D codegree values.

## 2. Randomly remove a small fraction of the root petals

The graph on N(x) is a perfect matching, whose pairs are root petals (complete triangles through x). Every y in Y_c uses exactly c distinct petals: it cannot neighbor both endpoints of one petal without supplying that petal's old edge with a second page.

Delete each root petal in its entirety independently with probability alpha=beta/108. Deleting whole triangles cannot deprive any other surviving old edge of its sole page. A candidate y is eligible when exactly c-2 of its c witnessed petals were deleted, leaving two residual neighbors at x. Its probability is
```
q = binom(c,2) alpha^(c-2) (1-alpha)^2 > 0,
```
constant for fixed D. We show existence of a deletion choice with all of:
- at most 2alpha*(d(x)/2) deleted petals;
- at least q|Y_c|/2 eligible candidates;
- at most 3q Delta eligible candidates on any individual residual witness u;
- at most 2q Delta eligible candidates adjacent to any given candidate y.

First follows from concentration. For the second, changing one petal can affect at most 2Delta candidate indicators; there are <=Delta/2 independent variables. Thus variance O(Delta^3) (or bounded differences) suffices, because the mean is >=q beta Delta^2.

For the witness load, condition its petal to survive. Each candidate containing u is then eligible with probability (c-1)alpha^(c-2)(1-alpha) = 2q/[c(1-alpha)] <=2q. There are <=Delta such candidates. Changing any other petal changes at most 2D of those indicators: each endpoint of the changed petal has <=D common neighbors with u, using the global codegree bound (also for old edges). The [bounded-differences inequality, McDiarmid 1989](https://doi.org/10.1017/CBO9781107359949.008) therefore makes the probability of exceeding the mean by q Delta at most exp(-Omega_D(Delta)). Conditioning on a deleted witness petal instead gives load zero. The same argument for candidates adjacent to a fixed y uses <=2D affected indicators (common neighbors of y and the changed petal endpoints), unconditional mean <=q Delta. A union bound over at most O(Delta^2) candidates and Delta witnesses now proves the simultaneous choice. The constants may be tiny but depend only on fixed D, and every claim concerns explicit petal indicators, not independent candidate events.

## 3. Insert the repaired two-page star

Join two eligible candidates in a conflict graph if they are adjacent originally or share a residual neighbor at x. The simultaneous bounds give maximum degree <=8q Delta. Select an independent set I, of size at least |Y_c|/(18 Delta)>=beta Delta/18 once Delta is sufficiently large. Add xy for each y in I.

Each new edge has exactly its two residual pages; two new edges cannot form a triangle because the targets are independent. Each old edge incident to x gains at most one page by residual witness disjointness. Each old edge away from x can gain only x as a page. Every old edge retained its original page after the full-petal deletion. The resulting graph is cap two, same order. Its gain is at least
```
|I|-3*(deleted petals) >= beta Delta/18 - 3alpha Delta >= beta Delta/36.
```
This proves Delta=O_D(g+1). If desired the concentration thresholds are polynomial in q^{-1} and beta^{-1} plus a log factor; no uniform growing-D claim is needed.

## 4. Convert maximum degree into an edge-count gap without radius-four packing

Gauss's moderate-pair/zero-fork admissible patch transversal supplies X' of size <=10g such that for every v outside X', its distance>=3 zone outside X' is independent (including vertices in other components). If no vertex lies outside X', then m<=Delta |X'|/2. Otherwise fix any v outside X'. Every edge has an endpoint in X' union the radius-two ball of v, whose size is <=10g+1+Delta^2. Hence
```
m <= Delta(10g+1+Delta^2) = O_D((g+1)^3).
```
This sharpens the previous radius-four packing's fourth-root bound and proves the stated theorem. The high-codegree growing-D sector remains open.

## Archive routes
- [Three-seed arbitrary-prefix masks and random thinning for full-pressure gates](https://github.com/eliottcassidy2000/math/commit/9bdc3d74467b5a1d18f4fa951d7f36f76d70a06d): thin actual allowed incidences, keeping each conflicting triangle rather than equating the local mask count with a legal insertion.
- [Erdős #25 quenched Haar survivor thinning](https://github.com/eliottcassidy2000/math/commit/4c99ca15a454098d0a46ee34e53746b61124ea91): independence belongs to the primitive marks, not every derived surviving event; here it is the root petals, not the target vertices.
- [Erdős #151 low-codegree triangle dual](https://github.com/eliottcassidy2000/math/commit/e3f9d7a5eb2791dc06abcdf799d24d613958f2f0): page witnesses define a literal conflict graph and keep the private-edge distinction before coarse counting.

## Finite controls
2,256 actual deletion/repair operations on KG(6,2) and small progression-free tripartite hosts, checking all surviving book counts. No positive asymptotic gain is inferred from these small hosts; they verify legality only. The proof of growing gain is the concentration argument above.
```js
function test(A){
 const n=A.length,V=Array.from({length:n},(_,i)=>i),N=i=>V.filter(j=>A[i][j]),C=(i,j)=>N(i).filter(k=>A[j][k]);let checks=0,best=-Infinity;
 for(let x of V){let pets=[],seen=new Set;for(let u of N(x))if(!seen.has(u)){let w=C(x,u)[0];pets.push([u,w]);seen.add(u);seen.add(w)}
 if(pets.length>15)continue;let Y=V.filter(y=>y!==x&&!A[x][y]&&C(x,y).length>=3);
 for(let mask=0;mask<1<<pets.length;mask++){let R=new Set;for(let i=0;i<pets.length;i++)if(mask>>i&1)for(let u of pets[i])R.add(u);let Q=Y.map(y=>({y,P:C(x,y).filter(u=>!R.has(u))})).filter(z=>z.P.length===2);let I=[];for(let z of Q)if(I.every(r=>!A[r.y][z.y]&&!r.P.some(u=>z.P.includes(u))))I.push(z);
 let B=A.map(r=>r.slice()),put=(u,v,b)=>{B[u][v]=B[v][u]=b};for(let i=0;i<pets.length;i++)if(mask>>i&1){let [u,w]=pets[i];put(x,u,0);put(x,w,0);put(u,w,0)}for(let z of I)put(x,z.y,1);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[i][j]){let c=V.filter(k=>B[i][k]&&B[j][k]).length;if(c<1||c>2)throw Error("pages")}
 best=Math.max(best,I.length-3*R.size/2);checks++;
 }
 }
 return {n,checks,best};
}
let K=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)K.push((1<<i)|(1<<j));let A=K.map(x=>K.map(y=>+(x!==y&&!(x&y))));let r=[test(A)];
for(let p of [7,11,13,17]){let S=[];for(let i=0;i<p;i++){let T=S.concat(i);if(!T.some(a=>T.some(b=>a!==b&&T.includes((2*b-a+p)%p))))S=T}
 let A=Array.from({length:3*p},()=>Array(3*p).fill(0));for(let x=0;x<p;x++)for(let s of S){let T=[x,p+(x+s)%p,2*p+(x+2*s)%p];for(let i of T)for(let j of T)if(i!==j)A[i][j]=1}
 let V=A.map((_,i)=>i);if(V.some(i=>V.some(j=>A[i][j]&&V.filter(k=>A[i][k]&&A[j][k]).length!==1)))throw Error("input");
 r.push(test(A));
}
console.log(r);
```
