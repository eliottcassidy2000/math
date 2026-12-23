# Modular-score completion: exact cactus saturation and theta defect

23 December 2026. Pure graph mathematics pass 156. Source inspiration: [note 156, MA circuit-size lower bound, README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000156-ma-not-fixed-polynomial-size/README.md), specifically its idea of recovering other values from a short common register. No verification of that paper's complexity theorem is claimed here.

Given a partially oriented complete graph, let G be the graph of still-free edges; scores of fixed edges can be subtracted. For integer q >= 2 let F_q(G) be the largest number of completions with one prescribed vector of outdegrees modulo q. Write beta = |E|-|V|+c(G).

**Theorem.** F_2(G)=2^beta. For every q>=3, F_q(G)<=2^beta, with equality iff G is a cactus forest (each edge belongs to at most one simple cycle). A noncactus always has F_q(G)<=3*2^(beta-2), and the constant 3/4 is attained by a theta (three internally disjoint paths between two vertices) plus any disjoint cactus components. In fact for any spanning forest T and tree-edge cut crossed by d nonforest edges,
    
    F_q(G) <= 2^(beta-d) max_a sum_{0<=j<=d, j mod q in {a,a+1}} binom(d,j).

**Proof.** Specify the beta nonforest bits. Reconstruct the forest bits by removing leaves and subtracting the assigned incident edges: the unknown edge has two outdegree contributions 0 and 1, distinct modulo q, hence at most one compatible choice. For q=2 every chord choice extends, because a nonempty fiber satisfies the total outdegree identity in each component. For a tree-edge cut, sum the outdegrees over one shore and subtract the internal edge count. This fixes the number of arcs leaving the shore modulo q. All d chord bits can be read as independent outgoing indicators (relabel bits by complement when needed); the sole crossing tree edge contributes 0 or 1. Counting permissible chord totals proves the stronger bound. If d>=2, fix all but two of its chord bits. The remaining possible totals are 0,1,1,2 up to translation; q>=3 distinguishes all three residues and only two adjacent residues are allowed. At most three of the four assignments survive. If every tree cut has d<=1 then fundamental cycles are edge-disjoint. Conversely a cactus has this property for every spanning forest. For completeness, edge-disjoint fundamental cycles imply each cycle is one of them: any cycle is a binary sum of fundamental cycles, and a union of two or more edge-disjoint cycles is either disconnected or has a vertex of degree >=4, not a simple cycle. Orient every cactus cycle coherently, independently choose its direction, and orient all remaining edges once. Each cycle reversal preserves exact outdegrees, producing 2^beta completions.

**Exact theta family.** Let G be r internally vertex-disjoint paths connecting two distinct terminals, with distinct edges. For q>=3 internal scores 0,1,2 are distinguished. A path's internal score profile forces every edge except when all its internal scores equal 1; in that case exactly the two coherent directions fit. (Propagation along the path proves this: two distinct compatible orientations must differ on every edge, and therefore require every internal score equal 1.) A direct single-edge path is also free. If exactly s paths are free, the named terminal score requires a fixed residue of their number oriented outward; the other terminal adds no independent constraint. Thus the fiber is exactly sum_{j congruent a (mod q)} binom(s,j). Its maximum over s<=r occurs at r because convolution by (1,1) never decreases the largest residue mass. In particular F_q(G)=max_a sum_{j congruent a} binom(r,j). For q=3 the roots-of-unity identity gives (2^r+2*cos((r-2a)pi/3))/3, hence max=ceil(2^r/3). For r=3 this is 3, versus cycle-space size 4; when q>=4 the maximum is also 3. Independence across components multiplies sizes. The tree-cut bound is actually sharp on every theta: d=r-1 on the tree path joining terminals, and Pascal gives exactly the stated maximum.

This distinguishes the binary parity shadow from the integer or higher-modulus score register: the first overlapping pair of cycle directions must pay at least one quarter of the nominal completion capacity. A score vector's existence (including Shannon's sharp modular-score threshold) and number of orientation lifts are different questions. No implication for Chan–Pak's Hamiltonian path counts or a general circuit lower bound.

## Historical roots

- [Forest comparison fibers and caterpillar saturation](https://github.com/eliottcassidy2000/math/commit/97e0f2e35a207335ac6ccef0fcea4a78176b86d8): another sharp tree-based recovery criterion.
- [Named degree parity and cyclic triangle mod-four cut clock](https://github.com/eliottcassidy2000/math/commit/6aa166899c14476d22a44a4ddddaeb10e8721c1b): the cut equation becomes an exact binomial residue count.
- [Rooted odd-cut matching rank](https://github.com/eliottcassidy2000/math/commit/8d21ef52e7f1b99beadb5e7ccabf24a0182f54cb): recover from independent star/forest coordinates, retaining the physical edge mark.
- [Shannon's sharp ordinary/strong modular score threshold](https://github.com/eliottcassidy2000/math/commit/8dec5c893ed35de50071e588662a9b2a8ffad06b) concerns existence on complete graphs; here the free-edge graph controls ambiguity.

## Finite audit

All 1,099 labeled graphs at n=1,...,5, with 59,809 orientations in total, were enumerated for q=2,3,4,5. 691 cactus graphs attained the cap over every q; 408 noncactus graphs met 3/4 or smaller for q>=3. Zero failures. The following replay uses exact integers.

```js
for(let n=1;n<=5;n++){
 let E=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E.push([u,v]);
 for(let mask=0;mask<2**E.length;mask++){
  let G=E.filter((_,i)=>mask>>i&1),p=Array.from({length:n},(_,i)=>i);
  let find=i=>p[i]===i?i:find(p[i]),T=[],C=[];
  for(let [u,v] of G){let a=find(u),b=find(v);if(a===b)C.push([u,v]);else{p[a]=b;T.push([u,v])}}
  let d=0;
  for(let i=0;i<T.length;i++){
   let S=new Set([T[i][0]]),prev=-1;
   while(prev!==S.size){prev=S.size;for(let j=0;j<T.length;j++)if(i!==j){let [u,v]=T[j];if(S.has(u)||S.has(v)){S.add(u);S.add(v)}}}
   d=Math.max(d,C.filter(([u,v])=>S.has(u)!==S.has(v)).length);
  }
  for(let q of [2,3,4,5]){
   let F=new Map;
   for(let a=0;a<2**G.length;a++){let s=Array(n).fill(0);G.forEach(([u,v],i)=>s[a>>i&1?u:v]++);let k=s.map(x=>x%q).join(",");F.set(k,(F.get(k)||0)+1)}
   let M=Math.max(...F.values()),B=2**C.length;
   if(q===2||d<=1 ? M!==B : M>3*B/4)throw Error("counterexample");
  }
 }
}
```
