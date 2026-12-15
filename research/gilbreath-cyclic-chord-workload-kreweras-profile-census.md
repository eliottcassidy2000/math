# The full cyclic chord-bank workload is a Kreweras complement

Continue the [chord junction-tree count](https://github.com/eliottcassidy2000/math/blob/876f65f558153c16f50d5d5b17290532ea806e08/research/gilbreath_tiled_theta_lane_a_sharp_repair_and_chord_junction_tree.md). In this note a bank is a simple set of unrestricted comparison chords on t numbered cyclic boundaries separating t fault slots; the earlier lie has been spent. The question is what exact signature collisions this batch leaves.

Let α_j count the crossing-or-touching components with j boundaries (including untouched singletons), and β_j count signatures shared by j fault slots. Put c=sum α_j and s=sum β_j. Feasible profiles must have sum jα_j=sum jβ_j=t and c+s=t+1. **Every such pair is feasible over unrestricted chords.** The exact number of banks with those profiles is
```
t (c−1)! (s−1)! · product_j g_j^(α_j) / product_j (α_j! β_j!).
```
Here g_j is the number of simple chord banks whose crossing-or-touching support is one entire j-boundary component, with g_1=1 for a singleton. Thus, given only c components, the smallest possible worst collision class is ceil(t/(t−c+1)), and the largest is c. Identical counts of distinct signatures can leave very different next-round work.

## Why the complement is the correct second partition

The support components are a noncrossing partition π of the boundaries. Insert one fault slot between successive boundaries. In [Kreweras' construction](https://www.sciencedirect.com/science/article/pii/0012365X72900416) the complementary partition groups interleaved slots in the same region between the convex hulls of the original blocks. Chords of a component are contained in its own hull, so slots grouped by the complement have identical answers. The complement and the signature partition both have t−c+1 classes (the latter by the junction-tree lemma). Thus their classes coincide, with the cyclic indexing convention fixed by the placement of the slots.

The [dual bipartite plane tree](https://arxiv.org/pdf/1503.09174) for π and its complement has t edges, with degrees on the two colors recording the block sizes α and β. Conversely every plane bipartite tree rooted at a black-to-white edge gives one such boundary/slot partition pair: label edges in the long-cycle order given by the two successive color rotations, starting at the marked root edge. For assigned labels and prescribed degrees at the c and s vertices, the bipartite Prüfer formula gives (c−1)!(s−1)! divided by the product of (degree−1)! over the vertices. The cyclic orders at the vertices cancel that denominator exactly. Rooting contributes t. Assigning degree types to the two color-label sets and then forgetting those labels leaves the denominator product (α_j! β_j!). A tree with the requisite degree sequences exists by the same formula. This proves feasibility and the count of support partitions; decorating each support block independently contributes g_j. The rotations are marked by the numbered boundary cycle, so the count does not quotient by rotation or reflection.

For the worst collision formula, the s signature degrees are positive and sum to t. Their most balanced profile attains the ceiling and the profile (c,1,…,1) attains the maximum. Each can be paired with any valid component degree profile with these c and s.

## The connected simple-bank sequence

Write m_j=2^binom(j,2), the number of all simple chord sets, and M(z)=1+sum_(j≥1) m_j z^j. The unique decomposition into crossing-or-touching components gives
```
M(z) = 1 + sum_(j≥1) g_j (z M(z))^j.
```
Indeed the block containing the first boundary has j cyclic gaps, each with its own independent chord bank. This is the noncrossing moment–cumulant relation in [simply generated noncrossing partitions](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/abs/simply-generated-noncrossing-partitions/C9AF65A51ADBBBB14FC5D02730C4B4B5), with a concrete fault-bank interpretation, not a probability assertion. The first values of g_j are 1,1,4,39,748,27162. One can also track read count by replacing m_j with (1+u)^binom(j,2) and weighting the connected decorations by u per chord; the profile formula then computes its exact read-count distribution.

The formula was checked against the actual XOR signatures on every simple bank through six boundaries (33,867 banks, including the singleton). It does not enumerate physical dyadic realizations: a perfectly balanced signature profile can require chords that the prime-array index set cannot supply.

```js
function census(N=6){
 const fac=n=>n<2?1:fac(n-1)*n;
 const g=[0,1,1,4,39];
 function coeff(M,d,n){let a=Array(n+1).fill(0);a[0]=1;while(d--){let b=Array(n+1).fill(0);for(let i=0;i<=n;i++)for(let j=0;i+j<=n;j++)b[i+j]+=a[i]*M[j];a=b;}return a[n];}
 const M=Array.from({length:N+1},(_,i)=>2**(i*(i-1)/2));for(let n=1;n<=N;n++)g[n]=M[n]-Array.from({length:n-1},(_,j)=>g[j+1]*coeff(M,j+1,n-j-1)).reduce((a,b)=>a+b,0);
 let count=0;
 for(let n=1;n<=N;n++){
  const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);
  const H=new Map();
  for(let mask=0;mask<1<<P.length;mask++){
   const U=Array.from({length:n},(_,i)=>i);
   function f(x){return U[x]===x?x:(U[x]=f(U[x]));}function join(x,y){U[f(x)]=f(y);}
   const q=[],bits=new Int32Array(n);
   for(let i=0;i<P.length;i++)if(mask>>i&1){const [a,b]=P[i];for(const [c,d] of q)if(a<c&&c<b&&b<d||c<a&&a<d&&d<b)join(a,c);join(a,b);q.push([a,b]);for(let j=a;j<b;j++)bits[j]|=1<<i;}
   function hist(xs){const C=new Map();for(const x of xs)C.set(x,(C.get(x)||0)+1);return [...C.values()].sort((a,b)=>a-b);}
   const key=JSON.stringify([hist(U.map((_,i)=>f(i))),hist(bits)]);H.set(key,(H.get(key)||0)+1);count++;
  }
  for(const [key,v] of H){const [a,b]=JSON.parse(key);
   const denom=x=>{const M=new Map();for(const u of x)M.set(u,(M.get(u)||0)+1);return [...M.values()].reduce((t,h)=>t*fac(h),1);};
   const e=n*fac(a.length-1)*fac(b.length-1)/denom(a)/denom(b)*a.reduce((x,y)=>x*g[y],1);
   if(e!==v)throw Error([n,key,e,v]);
  }
 }
 return {g,count};
}
console.log(census());
```
