# Modular reflection charts for privateless even bipartite components

[Ramanujan's alternating matching construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_erdos19_even_hubs_bipartite_pairing_surgery_zigzag_20261212.md) gives a cyclic chart for a privateless component at its own footprint. Some of those charts can be packed in a bigger modulus, but no finite integer chart works, even with arbitrary holes. The correct replacement in the two-color model is a coset pair, with a CRT packing constraint.

We consider connected bipartite intersection components of a linear hypergraph, with every large edge of even size and each vertex of the component shared by two large edges. The ordinary pairs may be arbitrary; for necessity take **every** pair not already covered by a large edge as an ordinary 2-edge. Use two distinct colors c,d for the two banks, and color ordinary pairs by endpoint sums. This is a restricted certificate for [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19), not a lower bound on general colorings.

## 1. Invariance, and why an integer chart is impossible

Let S be the label set of one such component, in either the integers or Z/MZ. Every x∈S needs both colors. If a distinct mate c−x or d−x lies outside S, that pair is ordinary in the full-complement test and creates a conflict. In the modular case the ambient M labels are all present; an outside label may be an ordinary-only vertex. For the analogous integer *self-contained* template we require every requested mate to be in the component or to equal x, so the chart can be packed without assuming external vacancies. Consequently S is invariant under both involutions. Their composition is translation by c−d. No nonempty finite integer S can satisfy this for distinct c,d, even if S has arbitrarily many holes. In Z/MZ put

    g=gcd(M,c−d),   q=M/g.

Then S must be a union of residue cosets modulo g, each of size q. In particular q≥2 and q divides |S|. A proper privateless component is impossible with two colors in prime ambient modulus, or more generally when its size is coprime to M. This obstruction allows borrowing from the other bank whenever that pair is already covered; it is not contingent on the narrower construction below.

On the g cosets the two reflections induce the same map r→c−r. Two exchanged cosets form one alternating cycle of length 2q: translation by c−d is transitive within either coset, and one reflection switches between them. A self-coset instead has an alternating path on q sites; the fixed points of the two reflections in that coset complete the endpoints. In fact on the cyclic q-coordinate the color difference is a unit. When q is odd each reflection has one fixed point; when q is even the unit difference flips parity and one reflection has two fixed points while the other has none. No two distinct labels can be matched by both colors.

## 2. Packing the single-cycle certificates

Let a component have 2q vertices with q≥2 and q|M. Its actual vertices are the edges of its bipartite intersection graph. The degrees of that graph are the even hyperedge sizes, so an Euler circuit exists. List its actual vertices in circuit order; consecutive pairs lie in alternating red and blue hubs. This gives a single alternating matching cycle on the component. Choose any two distinct residues r,s mod g=M/q (where g≥2). With c≡r+s mod g and d=c+g mod M, those two cosets are an alternating 2q-cycle. Match the two cycle orders, retaining the alternating colors. Every required pair is now covered by its own bank, and every potential cross-component mate lies in the same coset pair. Thus these certificates combine for any family of disjoint chosen coset pairs.

* **Divisibility-chain packing.** Suppose all q_i divide M, the q_i are totally ordered by divisibility, and Σ 2q_i≤M. Allocate in decreasing order of q_i. Each earlier used coset is a disjoint union of currently sized cosets. The remaining capacity is therefore divisible by the current size and contains at least two such cosets. This packs every component. In particular this applies at prime-power M whenever each half-size divides M.
* **Exact two-component test for this method.** For two components write g_i=M/q_i and a=gcd(g_1,g_2). A coset of modulus g_1 and one of modulus g_2 intersect exactly when their residues agree mod a. To choose two distinct cosets for component i therefore uses at least m_i=ceil(2/(g_i/a)) residues mod a, and one can use exactly that many. Consequently disjoint charts of this particular type exist exactly when a≥m_1+m_2. For example M=60 and q_1=12,q_2=15 leave six sites spare in the aggregate, but g_1=5,g_2=4 are coprime, so the CRT forces overlap. This is an obstruction to these *single-cycle* charts, not a claim ruling out multiple-cycle charts or other colorings.

## 3. Exact certificate formulation at odd M

For odd M there is only one fixed label for each reflection in the entire ambient group. Since |S| is even, an involution preserving S cannot have exactly one fixed point. Thus S contains no fixed label and uses exclusively exchanged coset pairs; 2q divides |S|. This constraint holds even when a mate can borrow a pair in the opposite bank.

For a **same-bank certificate** (each required mate is specifically covered by a hub of that color), a single connected component has an exact additional description in odd modulus: its bipartite intersection graph must admit an edge decomposition into closed trails of length 2q for some divisor q≥2 of M. Necessity follows by reading each alternating mate cycle as a trail through distinct actual intersection edges; the colors locate consecutive shared hubs on opposite sides. For sufficiency, pad nothing: choose c=0, d=M/q; the nonzero cosets mod g pair off under r→−r. With |S|≤M and |S|/(2q) integral, there are enough of these pairs because g is odd. Place one trail in each. This is exact for the same-bank mechanism only. Other-banked borrowing could admit other charts; it does not remove the coset invariance constraint.

## Replay and archive inputs

The replay classifies 30,438 reflection orbits through M=48 and checks 441 instances of the two-component CRT test by exhaustive residue choices.

* [Reciprocal Moore Latin boards](https://github.com/eliottcassidy2000/math/commit/50aedc50b83db30229c963c5c4fcd3238cd95361): keep actual mates rather than only a color count.
* [Grid-invisible runner pinches](https://github.com/eliottcassidy2000/math/commit/a81a726d0e4d6e6afd13be46c553617ea58b2595): compare integer and cyclic chart constraints separately.
* [Short-voltage-loop Fourier contraction](https://github.com/eliottcassidy2000/math/commit/216540d0f271e54057ca66c8c2d35c33b1bdd319): derive the actual orbit from a translation before testing which local matches survive projection. These are archive analogies, not identifications with the corresponding arithmetic objects.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let pairs=0,orbits=0;
for(let M=3;M<=48;M++){
 for(let c=0;c<M;c++)for(let d=0;d<c;d++){
  const g=gcd(c-d,M),q=M/g,seen=new Set();
  const s=x=>(c-x+M)%M,t=x=>(d-x+M)%M;
  for(let a=0;a<M;a++)if(!seen.has(a)){
   const O=[a];seen.add(a);
   for(let k=0;k<O.length;k++)for(const z of [s(O[k]),t(O[k])])if(!seen.has(z)){seen.add(z);O.push(z);}
   const self=(c-2*a)%g===0;
   const nfix=O.reduce((n,x)=>n+Number(s(x)===x)+Number(t(x)===x),0);
   if(O.length!==(self?q:2*q)||nfix!==(self?2:0))throw Error("orbit");
   orbits++;
  }
 }
 const D=Array.from({length:M},(_,i)=>i+1).filter(g=>g>=2&&g<M&&M%g===0);
 for(const g of D)for(const h of D){
  const d=gcd(g,h),need=g===d?2:1,need2=h===d?2:1;
  let ok=false;
  for(let a=0;a<g;a++)for(let b=a+1;b<g;b++){
   let avail=0;for(let z=0;z<h;z++)if((z-a)%d&&(z-b)%d)avail++;
   if(avail>=2)ok=true;
  }
  if(ok!==(d>=need+need2))throw Error("packing");
  pairs++;
 }
}
console.log([orbits,pairs]);
```
