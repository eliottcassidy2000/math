# Which directions can a Hamilton path omit? A binary Cayley criterion

The folded address from the tournament observer discussion leads to a constrained Hamilton-path problem. This is a direction-budget refinement of a known family of the [open Lovász Hamilton Path problem on Conjectures.io](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture), not a proof for general vertex-transitive graphs. The underlying Hamilton-connectedness/Hamilton-laceability of ordinary and folded cubes is known; compare [Hsieh, Hamiltonian-connectivity and strongly Hamiltonian-laceability of folded hypercubes](https://www.sciencedirect.com/science/article/pii/S0898122107000594) and the [Hamilton Compression of Highly Symmetric Graphs](https://link.springer.com/article/10.1007/s00026-023-00674-y). The claim here is the exact minimum **number of distinct generators used** between prescribed endpoints, for every binary generating system.

## The direction-budget theorem

Let S be nonzero vectors spanning V=F_2^r, r>=1, and let G=Cay(V,S). A direction is the label s of an edge u--(u+s). For a basis B contained in S write ℓ_B for the unique covector taking value 1 on each vector of B. Split S into its binary matroid components, equivalently the connected classes obtained from fundamental supports in any one basis (see below). Their spans give a direct sum for V. Call a component rigid if a covector on its span takes the value 1 on every generator in it; call the others flexible.

Given distinct endpoints with difference d:
* If d has a nonzero projection to some flexible component, **r** directions are necessary and sufficient.
* Otherwise every basis gives the same parity ε on d, by summing the rigid-component covectors. If ε=1 the minimum is again **r**. If ε=0 but some component is flexible, the minimum is **r+1**. If all components are rigid, ε=0 forbids any Hamilton path for these endpoints.

In particular the affine hull of the ℓ_B is exactly the affine space of all covectors that equal the fixed covectors on the rigid summands. We assert an affine hull, not that every point in it is an actual basis parity.

## Basis parity lemma

Fix B. Make a bipartite support graph with row vertices b in B and column vertices e in S\B, joining b to e when the expansion of e in B uses b. The row spans of its components form a direct sum and each column is wholly in just one summand. Hence any other basis of S splits into bases of those summands. A component is rigid exactly when every one of its columns has **odd** support size in B; the putative covector must equal 1 on each row, so this can be read in one basis. These are the usual components of the represented matroid, since each fundamental support together with its column is a circuit and the displayed direct sum prevents any circuit from crossing components.

Suppose all basis parities agree on d. In any basis, if an external column e has even support size, pivoting it into the basis at any row b in its support changes the parity on d by exactly d_b, the old b-coordinate of d. Indeed the difference of old and new parity covectors is zero on the common rows and takes value 1 on e; this is the b-coordinate covector. Therefore d_b=0 for every row incident to an even column, in every basis.

Now suppose some row of a flexible component has d_b nonzero. Choose a shortest support-graph path from any even column to any nonzero row in the component. Write it
       
    e_0, b_1, e_1, b_2, ..., e_(k-1), b_k.
       
All intervening rows have d_b=0 and intervening columns have odd support; shortestness also rules out any chord joining nonneighbors. Starting at b_1, pivot e_1 into the basis there; then pivot e_2 at b_2, and so on. Every entering column keeps its original row coordinates until its own turn, since it did not use earlier pivot rows. Each pivot keeps the parity covector on the whole space (the entering column already had value 1), and it leaves the coordinates of d on all unchanged rows alone (the removed coordinate was zero). At each step e_0 gains the next path row with coefficient 1, because row elimination adds the entering column and the path had no chord to that next row. At the end e_0 still has parity 0 but now meets b_k, where d is nonzero. This contradicts the even-column test in the new basis. Thus constancy of all ℓ_B on d requires its flexible projections to vanish. Conversely that condition plainly suffices. Annihilating the span of differences of covectors now gives the asserted affine hull and the exact parity test.

## Routing from the parity test

Fewer than r generators cannot span V, so cannot yield a Hamilton path. Exactly r are a basis, and the resulting graph is an ordinary r-cube. Its endpoints must have opposite parity and that suffices. An induction constructs the path: split on a coordinate on which endpoints differ, choose a bridge index whose parity on the remaining coordinates is opposite to the first endpoint, and recurse on each half. The endpoints have the same parity on the remaining coordinates, so the same bridge works in both halves.

When no basis works but the graph is not bipartite, add to any basis one column of even support size k>=2. The resulting graph is the Cartesian product of a folded cube from an odd circuit of size k+1, with an ordinary (r-k)-cube. The odd folded factor is Hamilton-connected by the omission construction below. The Cartesian product of a Hamilton-connected graph with at least three vertices and K_2 is Hamilton-connected: for endpoints in one layer, splice a Hamilton path of the other layer into an edge of a Hamilton path in the first; for endpoints in different layers, choose a bridge index different from both endpoint indices and use a Hamilton path in each layer. Iterate. Thus r+1 is sufficient without using the general abelian Cayley Hamilton theorem.

## Exact omission law for folded tournament addresses

Use the folded quotient F_2^m/<1^m> with its m coordinate generators, m odd >=3. The difference of distinct endpoints has one odd-weight representative, say of weight k; the other representative is its complement. The least possible budget is m-1, and the **exact** number of eligible omitted directions is m-k: any coordinate outside the odd support works, since deleting it yields a basis cube and the odd representative becomes its ordinary difference. Any coordinate inside that support forces the even representative instead and fails. This is a classification on the folded **target** of the mixed-contact address, not a Hamiltonicity claim for an induced contact graph with missing vertices or edges. For even m the same argument gives all m omitted directions for opposite-parity endpoints, none for equal parity.

The odd case also exhibits a cover obstruction: every Hamilton cycle in the folded target lifts to two disjoint cycles in the original m-cube. The parity-vector of its color usages lies in {0,1^m}; the latter has odd weight but the cycle length 2^(m-1) is even. So the lift returns to its starting sheet despite the abundance of Hamilton paths omitting one color. This distinguishes an endpoint route from its winding in the original tournament address. Compare the archive's [faithful chord-necklace frame](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57) and [eight-tile nested tournament encoding](https://github.com/eliottcassidy2000/math/commit/dbb31b6cb145310355dc126e2c695b99e7844b1f).

## Exact replay

The program compares every endpoint difference with all basis parities in every spanning binary generating set through rank four (31,329 sets, 469,137 set/difference combinations); it also constructs and checks 7,054 folded target routes through m=11. The basis-covector table is filled by a Boolean subset transform, not by filtering on the predicted classification.

```js
const parity=x=>{let s=0;for(;x;x&=x-1)s^=1;return s};
let sets=0,pairs=0,paths=0;
for(let r=1;r<=4;r++){
  const q=1<<r, M=1<<(q-1), hull=new Uint32Array(M),base=Array(M).fill(null);
  function walk(b,s,last){
    if(b.length===r){const x=s.findIndex((v,i)=>i&&v<0);if(x!==-1)throw Error("span");
      let l=0;while(!b.every(u=>parity(l&u)))++l;
      let mask=0;for(const a of b)mask|=1<<(a-1);
      hull[mask]|=1<<l;base[mask]={b,s};return;}
    for(let a=last+1;a<q;a++)if(s[a]<0){
      const t=s.slice();for(let i=0;i<q;i++)if(s[i]>=0)t[i^a]=s[i]|(1<<b.length);
      walk([...b,a],t,a);
    }
  }
  walk([],Array.from({length:q},(_,i)=>i?-1:0),0);
  for(let j=0;j<q-1;j++)for(let s=0;s<M;s++)if(s>>j&1){
    hull[s]|=hull[s^(1<<j)];base[s]??=base[s^(1<<j)];
  }
  for(let S=0;S<M;S++)if(base[S]){
    let {s}=base[S], comps=Array.from({length:r},(_,i)=>1<<i), odd=[];
    for(let e=1;e<q;e++)if(S>>(e-1)&1){
      let c=s[e], u=0;for(let i=0;i<r;i++)if(c>>i&1)u|=comps[i];
      for(let i=0;i<r;i++)if(u>>i&1)comps[i]=u;
      if(!parity(c))odd.push(c);
    }
    let bad=0;for(const c of odd)for(let i=0;i<r;i++)if(c>>i&1)bad|=comps[i];
    for(let d=1;d<q;d++){
      let seen=0;for(let l=0;l<q;l++)if(hull[S]>>l&1)seen|=1<<parity(l&d);
      const want=s[d]&bad?3:1<<parity(s[d]);
      if(seen!==want)throw Error([r,S,d,seen,want]);
      ++pairs;
    }++sets;
  }
}
function lace(a,b,mask){
  if(!parity(a^b))throw Error("not odd");
  if(!(mask&(mask-1)))return [a,b];
  const p=(a^b)&(b^a)*-1, rem=mask^p, bridge=a^(rem&-rem);
  return [...lace(a,bridge,rem),...lace(bridge^p,b,rem)];
}
for(let m=3;m<=11;m+=2)for(let d=1;d<1<<(m-1);d++){
  let odd=parity(d)?d:d^((1<<m)-1);
  for(let j=0;j<m;j++)if(!(odd>>j&1)){
    let p=lace(0,odd,((1<<m)-1)^(1<<j));
    if(p.length!==(1<<(m-1))||new Set(p).size!==p.length||p.at(-1)!==odd ||
        p.some((x,i)=>i&&((x^p[i-1])&((x^p[i-1])-1))))throw Error("route");
    ++paths;
  }
}
console.log({sets,pairs,paths});
```
