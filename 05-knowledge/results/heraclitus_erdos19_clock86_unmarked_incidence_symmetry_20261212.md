# The four 86-clocks remain distinct after forgetting their affine coordinates

The [post-80 ruler census](https://github.com/eliottcassidy2000/math/commit/4313ce12a04f829194e38ba4f8ba5ced746b4852) gives four affine classes of nine-mark sets in ℤ/86. For each take the incidence graph (G_A) on two copies of ℤ/86, with edge (x_L\sim y_R) iff (y-x\in A). Then the four graphs are **pairwise nonisomorphic and pairwise noncospectral**. Their full automorphism group orders are respectively **172, 172, 516, 516** in the census order. In particular the affine stabilizer computes the actual automorphism count of the abstract incidence graph, not just the marked clock. The archive [cyclic orbit compression](https://github.com/eliottcassidy2000/math/commit/10f6b680a0096408274519c504a689d047642fd0) motivates first recovering a translation action from an intrinsic subgraph. This is a statement about the Sidon contact model, not a general coloring result.

## The absence graph forces an affine coordinate on either bank

Let (O=(\mathbb Z/86)\setminus(A-A)); write (E,F\subset\mathbb F_{43}) for its even and odd residues in CRT coordinates. The following table uses the four affine representatives of the census, in its listed order:
```
E                          F                       stab multipliers of (E,F)
4,10,13,18,21,22,25,30,33,39   0,6,37                ±1
6,7,8,35,36,37                0,13,18,20,23,25,30     ±1
10,16,17,26,27,33             0,9,11,20,23,32,34      ±1,±6,±7
10,16,17,26,27,33             0,5,8,13,30,35,38       ±1,±6,±7
```
Within either bank, two vertices have no common neighbor exactly when their difference is in (O). Call this intrinsically recoverable absence graph (G_O). Its parity character is an eigenvector with eigenvalue |(E)|−|(F)|. This is a simple eigenspace: the constant character has eigenvalue 13, and every other eigenvalue has the form
```
sum_(e in E) zeta^(ke) ± sum_(f in F) zeta^(kf),   k ≠ 0 mod 43
```
with ζ a primitive 43rd root. Such a number is rational only if the coefficients at all nonzero residues are equal, by the polynomial (1+Z+\cdots+Z^{42}). The table gives a sparse nonzero coefficient pattern off zero even after signed subtraction, so none of those eigenvalues is rational. This canonically recovers the two parity layers up to interchange. The argument applies also to an isomorphism between any pair from the table: if the parity eigenvalues differ, there is already no isomorphism.

Inside a parity layer the graph is the nonempty, noncomplete prime circulant (\mathrm{Cay}(\mathbb F_{43},E)). By [Burnside's prime-degree theorem as stated by Dobson](https://www.sciencedirect.com/science/article/pii/S0012365X07009363/pdf#page=3), its translation group is the unique Sylow-43 subgroup: the nontrivial graph rules out double transitivity. Thus any isomorphism of layers is affine (conjugate their translation subgroups and take the normalizer). After possibly swapping parity, an absence-graph isomorphism therefore acts as (x\mapsto u_i x+v_i) on layer (i=0,1). Because (F) is a nonempty proper subset, taking all edges across the layers with some fixed difference (f\in F) forces (u_0=u_1=u): otherwise the resulting target differences range over all of ℱ₄₃. Then the target (F') is (uF+(v_1-v_0)). The symmetry (F=-F) and (F'=-F') forces (2(v_1-v_0)=0), as a proper nonempty subset has no nonzero translation period in a prime group. Thus (v_0=v_1), so the absence-graph isomorphisms are globally affine in ℤ/86.

Each (G_A) is connected because its differences generate the clock (there is a unit difference). Its automorphisms preserve or exchange the banks. For a bank-preserving map, the preceding argument gives affine maps in the two banks; comparing the whole edge family of any fixed (a\in A) forces the slopes equal, as different slopes range over all 43 values when the source runs over a fixed parity. Hence the condition is (uA+t-s=A) for the two translations (s,t). There are 86 common translations and the affine multiplier stabilizer from the ruler census has order 1,1,3,3. Bank exchange ((x,L)\mapsto(-x,R)), ((y,R)\mapsto(-y,L)) always exists. The same reasoning forces any incidence-graph isomorphism to induce an affine equivalence of rulers, so the four affine orbits cannot merge.

## Exact spectral and six-cycle reads

The incidence matrix (M) has (MM^T=8I+J-\mathrm{Adj}(G_O)). Its squared singular values are thus obtained from the absence eigenvalues by subtracting each nonconstant one from 8; the constant line gives 81. Reducing the coefficient vectors of the displayed eigenvalues modulo (1+Z+\cdots+Z^{42}) gives four distinct multisets. This checks pairwise noncospectrality since the spectrum of the bipartite graph determines the squared singular values.

One simpler read already splits three bins. An unordered left triple forms a six-cycle exactly when each pair has a common neighbor and the three resulting neighbors are distinct. The count is the triangle count of (K_{86}-G_O), minus (86\binom93) triples with one common right neighbor. Inclusion–exclusion gives six-cycle counts **54,696, 54,610, 54,696, 54,438**. So the first and third need a finer read; the full spectrum separates them.

```js
const As=[[0,1,3,8,17,36,42,63,74],[0,1,3,10,22,27,38,42,56],
 [0,1,3,15,22,40,53,57,81],[0,1,4,12,18,33,40,42,67]];
const spins=new Set(), counts=[];
for(const A of As){
 const N=86,p=43,D=new Set(A.flatMap(x=>A.map(y=>(x-y+N)%N)));
 const O=Array.from({length:N},(_,i)=>i).filter(i=>!D.has(i)),E=O.filter(i=>!(i&1)),F=O.filter(i=>i&1);
 const eig=[];
 for(const t of [1,-1])for(let k=0;k<p;k++){
  const v=Array(p).fill(0);
  for(const e of E)v[e*k%p]++;
  for(const f of F)v[f*k%p]+=t;
  eig.push(v.slice(0,-1).map(x=>x-v[p-1]).join(","));
 }
 spins.add(eig.sort().join(";"));
 let m=0;for(const a of O)for(const b of O)if(O.includes((a-b+N)%N))m++;
 counts.push(N*(N-1)*(N-2)/6-N*13*(N-2)/2+N*13*12/2-N*m/6-N*84);
}
if(spins.size!==4||counts.join()!=="54696,54610,54696,54438")throw Error(counts);
console.log({spectra:spins.size,counts});
```
