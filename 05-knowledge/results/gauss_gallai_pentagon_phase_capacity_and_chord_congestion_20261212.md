# Sharp pentagon phase capacity with reusable reference chords

December 12, 2026. This is a theorem in the finite Gallai comparison model, not an arithmetic shtuka construction.

## Model and statement

Use just one comparison for each pair among m children at a linear node. Each comparison uses either a fixed reference or one of the hidden ancestor phase bits that can be read against that pair. The unknown order and phases are unrestricted. Relative to the baseline reference, the read is the order bit XOR its chosen ancestor bit. This is the setting of Euler's forwarding criterion and [Riemann's nine-vertex example](https://github.com/eliottcassidy2000/math/commit/b21f8be3ccc7de3dd050cc2dbb8b2c2913048b5c). We assume the designated phase bits are eligible on the entire node; the statement concerns capacity, not whether a given tree has that many ancestors.

A phase witness uses five pairs as the edges of a pentagon, all referenced to that phase, and its five diagonals against the fixed root. Pentagon edges are used by just one phase, but a fixed-root diagonal can witness several phases. Let D_L(m) be the maximum number of such witnesses when each diagonal is reused at most L times (L≥1). Then with B=binom(m,2),

    D_L(m) ≤ (L/(L+1)) B/5,
    D_L(m) = (L/(L+1) + o(1)) B/5 at each fixed L.

At L=1 and m=5^d the upper bound is exact, using [Littlewood's affine line construction](https://github.com/eliottcassidy2000/math/commit/4599b46d00ade5232b61e3e44a8f34b8b2a30d55). Allowing arbitrary reference chord reuse, the capacity of the full one-reference-per-pair model (not just the pentagon scheme) is asymptotic to B/5. In particular the sparse affine line density B/10 is not an asymptotic upper bound.

A further distance guarantee: if two phase vectors differ in h positions, the Hamming distance between the two read strings is at least ceil(h/L), regardless of the two chosen orders. This is phase distance, not correction of all errors in the underlying order.

## Why the local check works

A graph of reversed pairs between two total orders cannot induce C5. Orient reversal edges by the first order. On any directed path x→y→z of reversal edges the pair xz must also be reversed: both orders enforce their respective transitive comparisons. On a triangle-free odd cycle that would require alternate sources and sinks. Thus when a phase differs, its five-vertex test has at least one discrepant comparison. Phase cycle edges do not overlap; a chord can appear in at most L witnesses. Count incidences of discrepant positions with active witnesses to get the distance bound. In particular every phase is uniquely recoverable, and subtracting those phases recovers the entire order.

If k such witnesses exist, their 5k unique cycle pairs and at least 5k/L distinct fixed-reference pairs are disjoint. This proves the finite upper bound.

## Sharp density with bounded diagonal congestion

Take the binomial graph H=G(m,p) with p=L/(L+1). Present pairs are available as cycle sides, absent pairs as fixed-root diagonals. Create a 10-uniform auxiliary hypergraph: one vertex for each present pair, L different vertices (slots) for each absent pair. Every induced pentagon contributes one hyperedge for every choice of one slot for each of its five absent diagonals. A matching in the auxiliary hypergraph is exactly a packing into pair resources as defined above.

For a present pair the expected degree conditional on its status is

    6 binom(m−2,3) p^4(1−p)^5 L^5.

For one specified slot over an absent pair it is

    6 binom(m−2,3) p^5(1−p)^4 L^4.

These are equal at the chosen p. In each fixed five-vertex set there are six cycle orderings in which the designated pair is a cycle side and six in which it is a chord. Call the common expectation D=Theta_L(m³). For fixed pair, change of one other pair status changes its degree by O_L(m²) if the other pair touches it, and O_L(m) otherwise. Condition on the original pair's status. The sum of squared bounded-difference constants is O_L(m⁵); relative error m^(-1/4) then fails with probability at most 2 exp(−Omega_L(sqrt(m))). A union bound makes all degrees (1+o(1))D simultaneously. Distinct auxiliary vertices over one missing pair have codegree zero; underlying distinct pairs fix at least three board vertices and give codegree O_L(m²)=o(D).

Thus the [Pippenger–Spencer hypergraph coloring theorem](https://doi.org/10.1016/0097-3165(89)90074-5) gives (1+o(1))D matchings partitioning the hyperedges. The largest has size at least (1−o(1)) times the number of auxiliary vertices divided by ten, by summing degrees. With high probability there are (p+o(1))B present pairs and (1−p+o(1))B absent pairs, so the auxiliary vertex count is (p+L(1−p)+o(1))B=(2p+o(1))B. This proves the lower bound, with L fixed. It is an existence proof and does not promise efficient finite boards near the limit.

## Absolute upper bound within the one-reference model

Every phase must label at least five pairs. Otherwise changing just that phase produces a reversal graph with ≤4 edges. Every such graph is a disagreement graph of two orders. To see this, concatenate component orderings in the same component order. A connected component has at most five vertices. For up to four vertices the exact order replay below covers all masks (embed into the five-vertex replay with isolated vertices and restrict). With five vertices there are just three trees; examples of realizing pairs of orders on 01234 are:

- path 01,12,23,34: 02143 and 10324;
- star 01,02,03,04: 01234 and 12340;
- fork 01,02,03,34: 01243 and 12304.

Hence fewer than five pairs gives a collision by choosing suitable orders for the two phase states. Different phase labels occupy disjoint addresses, giving at most B/5. Take arbitrary fixed L in the lower bound and then L→∞ for the asymptotic limit. This assumes independent bits and a single phase reference (or root) per pair. It does not put an upper bound on models with arbitrary XOR combinations in an individual probe, nor improve trees with too few eligible phases.

## Small exact controls

The following Node-compatible replay enumerates all 120² order pairs, including all 386 masks of weight at most four. It also constructs and verifies finite pentagon witnesses with reusable chord slots. The seed is only a finite control; greedy packing here is not the asymptotic proof. At m=26 the replay picks respectively 13, 18, 9 and 3 pentagons for L=1,2,4,8.

```js
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(b=>[x,...b]));}
const orders=perms([0,1,2,3,4]).map(a=>{let z=0,k=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++,k++)if(a.indexOf(i)>a.indexOf(j))z|=1<<k;return z;});
let xor=new Set();for(let a of orders)for(let b of orders)xor.add(a^b);
const pop=x=>x===0?0:1+pop(x&(x-1));let small=0;
for(let x=0;x<1024;x++)if(pop(x)<=4){if(!xor.has(x))throw Error("small mask");small++;}
const cycles=perms([1,2,3,4]).filter(a=>a[0]<a[3]).map(a=>[0,...a]);
function sample(n,L,seed){
 const b=(x,y)=>Math.min(x,y)*n+Math.max(x,y);let K=n*n;
 let host=new Uint8Array(K),used=new Uint8Array(K),load=new Uint8Array(K),picked=[],all=[];
 const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;};
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)host[b(i,j)]=rnd()/2**32<L/(L+1);
 function five(a){if(a.length<5){for(let i=a.length?a.at(-1)+1:0;i<n;i++)five([...a,i]);return;}
   for(const cyc of cycles){let e=[],f=[];for(let i=0;i<5;i++){e.push(b(a[cyc[i]],a[cyc[(i+1)%5]]));f.push(b(a[cyc[i]],a[cyc[(i+2)%5]]));}if(e.every(j=>host[j])&&f.every(j=>!host[j]))all.push([e,f]);}
 }
 five([]);for(let i=all.length-1;i>0;i--){let j=rnd()%(i+1);[all[i],all[j]]=[all[j],all[i]];}
 for(const [e,f] of all){if(e.some(i=>used[i])||f.some(i=>load[i]>=L))continue;for(let i of e)used[i]++;for(let i of f)load[i]++;picked.push([e,f]);}
 for(const [e,f] of picked)if(e.some(i=>used[i]!==1||load[i])||f.some(i=>used[i]||load[i]>L))throw Error("packing");
 return [n,L,all.length,picked.length,Math.max(...load)];
}
console.log({small,missing:1024-xor.size});
for(const L of [1,2,4,8])console.log(sample(26,L,20261212));
```
