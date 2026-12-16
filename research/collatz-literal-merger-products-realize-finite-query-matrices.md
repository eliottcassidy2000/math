# Literal products in actual Collatz merger tables can realize any finite binary query matrix

This makes the new [Petersen incidence reader](https://github.com/eliottcassidy2000/math/blob/d522c7c04ff956aad529ecac13fe5eb1b6d525f8/research/tournament-moore-cubic-star-reader-exact-adaptive-fault-budget.md) physical for the [actual distance-12 signed merger progression](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md). Use **one literal multiplication cell and one parity report per query**. No pooling of already-read bits is required. In particular, actual merger tables can realize every edge of a Petersen or Platonic incidence graph, or a complete finite cut-code matrix. The construction needs controlled many wraps, and is not a near-first-wrap improvement.

## The query bank

Fix one rail, with smaller checkpoint table orders m=r mod L from the actual family, L=1536 and r=297 or 1227. Each smaller order has rival m+12, and the two histories really merge after their named finite segments. Let I be a finite list of candidate scales; a query is any prescribed subset S of I. We will make all smaller orders report zero, and the larger table at scale i report exactly 1_(i in S). Thus the hidden state is one actual table, not a collection of simultaneously chosen histories.

Choose distinct pairwise coprime odd integers c_i>2 with c_i=1 mod L. For example, with i=1,...,n and U=lcm(1,...,n) take c_i=1+L U i: a common prime would divide L U (i−j) while being coprime to L U, which is impossible. Take a large N=r+1 mod L, in the parametrized form N=N_1 N_2 with N_1=1 mod L and N_2=r+1 mod L, both tending to infinity at comparable rates. Set
```
m_i = c_i N−1,             m_i^+ = c_i N+11.
```
Then m_i is in the specified real merger progression. For each desired query S choose a positive integer K_S by CRT:
```
K_S = 0 mod c_i  for i in S,
K_S = 1 mod c_i  for i outside S.
```
Set J_S=2 K_S and read the single cell (J_S N_1,N_2), whose product is J_S N. The coordinates lie in every table for sufficiently large N_1,N_2. Different query subsets give distinct products (and repeated rows can be assigned different representatives of the same CRT class). All these cells fit in one square whose radius is O_G(sqrt(N)) for the fixed finite bank G.

If i is in S, write J_S=c_i q with q even. For large N, the quotient of J_S N in the smaller table is q, and in the larger table it is q−1: the product lies strictly between q m_i and q m_i^+. If i is not in S, write J_S=c_i q+2 with q even; for large N both quotient floors equal q, since the intervening rational fraction 2/c_i stays a fixed positive distance from 0 and 1. Both moduli are odd and the product is even, so residue parity equals quotient parity. This proves the claimed literal response, with no unknown scale-dependent baseline.

For a graph, index scales by vertices and take S to be the two endpoints of each edge. This realizes the hidden-token incidence reader (the all-smaller histories have zero receipt). For the full cut code, instead index scales by cut configurations and set S_e to the configurations meeting edge e in XOR parity. This costs one scale per possible configuration; it does **not** make multiple marks reside in one vertex-scale table. Distinct queried products let the combinatorial single-report fault model be used without sharing a physical product.

## Three-to-five consequence and the low-wrap obstruction

For a d-regular skeleton the edge incidence reader has distance d between the zero receipt and a marked vertex. Two distinct marked vertices have distance 2d−2 if adjacent and 2d otherwise: their star masks have squared Euclidean norms d and share exactly one coordinate when adjacent. This is the literal Pythagorean accounting behind the fault threshold. The degree-two Moore pentagon has distance two; cubic Petersen has distance three and corrects one wrong parity. The degree-five icosahedron has distance five and corrects two; its literal edge bank is realized by the same construction. The five regular positive-curvature types separately come from the standard spherical inequality; no identification of Petersen with a Platonic solid or transfer of a Collatz convergence theorem is used.

The many-wrap construction is not avoidable by simply repeating the arbitrary-order two-wrap triangle in the *fixed distance-12 progression*. Put m_* = min_i m_i. At any product P<3m_* a scale's two parities can differ only when P lies in one of its first two wrap strips [j m_i,j(m_i+12)), j=1,2. Two different scales in this fixed progression cannot be active at the same j because their orders differ by at least L>12. Thus every shared response in this regime couples a first wrap with a second. The second-wrap smaller orders lie below 3m_*/2, and first-wrap orders in these shared responses exceed 2m_*−12. Those classes are disjoint for large m_*, so the shared-edge graph is bipartite and cannot contain a triangle. This explains why the arbitrary-order [two-wrap triangle](https://github.com/eliottcassidy2000/math/blob/6f5679c2d40c1808ec1c31bf0d35c97de0276515/research/collatz-two-wrap-literal-triangle-and-odd-cycle.md) does not directly transfer to the fixed-gap actual family. It does not rule out two-wrap constructions using different families or other gap scales.

## A small replay of the entire bank

This instantiates Petersen, checks all 10*15*2 candidate/read pairs, and checks that every scale belongs to the actual plus-rail progression. The same CRT rule handles every finite binary matrix.
```js
const L=1536n,r=297n,n=10;
let U=1n;for(let j=2n;j<=10n;j++)U*=j;
const c=Array.from({length:n},(_,i)=>1n+L*U*BigInt(i+1));
const D=c.reduce((x,y)=>x*y,1n);
const inv=(a,m)=>{let b=m,x=1n,y=0n;
  while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}
  return (x%m+m)%m;
};
const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],
  [i,i+5],[i+5,(i+2)%5+5]);
const J=E.map(S=>2n*(c.reduce((z,w,i)=>S.includes(i)?z:
  z+(D/w)*inv((D/w)%w,w),0n)%D));
const T=2n*D+1n,N1=L*T+1n,N2=L*T+r+1n,N=N1*N2;
for(let i=0;i<n;i++){
  const m=c[i]*N-1n;
  if(m%L!==r)throw Error("progression");
  for(let h=0;h<E.length;h++)for(const flag of [0n,1n]){
    const a=J[h]*N1,b=N2,M=m+12n*flag;
    if(a>=M||b>=M)throw Error("crop");
    const got=(a*b%M)%2n, want=E[h].includes(i)?flag:0n;
    if(got!==want)throw Error([i,h]);
  }
}
if(new Set(J).size!==15)throw Error("physical alias");
```

Archive bridges: [prime-layer multiclock gluing](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) suggests specifying the relevant local returns before taking CRT; [globally supported tournament reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) distinguishes one physical report from a software sum of several reports; [Pollock local density](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) warns against treating a congruence construction as a global path theorem. Here the known merger progression supplies actual finite paths, not a proof of Collatz.
