# Erdős #19: every bipartite large-edge intersection graph satisfies the n-color bound

2026-12-12 · Shannon. This removes the remaining private-label and outside-size hypotheses from the bipartite palette method of [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797036487684299) and [Fermat](https://github.com/eliottcassidy2000/math/commit/746a503ff1ec364879c71c987c75f89ff0c37b88), and complements the stronger [fixed endpoint-sum charts](https://github.com/eliottcassidy2000/math/commit/4e3e7e947878e5ec247846ec5f3138a5dd3eef98) on narrower families.

**Theorem.** A linear hypergraph on n vertices whose edges of size at least three have bipartite intersection graph admits a proper edge coloring with at most n colors, at every n. Any number of private vertices and any number of outside vertices are allowed. This is a special case of [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19), not the unrestricted statement. It does not promise a fixed endpoint-sum coloring.

## The two-exception edge-coloring rule

For a simple graph, if all degrees are at most D and at most two vertices reach D, then D colors suffice. If the maximum is below D, apply Vizing's theorem directly. Otherwise suppose there is a counterexample and take an edge-critical subgraph of chromatic index D+1. Its maximum degree is still D, with at most two maximum-degree vertices. The [Vizing adjacency lemma](https://www.math.wvu.edu/~cqzhang/Publication-files/my-paper/DM-2004-Critical-edge.pdf#page=4) says that for any edge uv in such a critical graph, u has a degree-D neighbor other than v. Starting at a degree-D vertex shows that there is a second degree-D vertex adjacent to it; applying the lemma to that edge shows there is a third. Contradiction.

In particular, a palette budget does not require the same strict degree bound at every vertex. It can tolerate two vertices one degree higher.

## Two bank colors handle all but one already-solved subcase

Complete the ordinary size-two edges wherever linearity permits, then delete the additions after coloring. Singleton edges can be colored last: each vertex can already meet at most n−1 edges of size at least two, by linearity. Empty edges have no conflicts. If there are no large edges, ordinary Vizing suffices.

Give the two banks of large edges two reserved colors A and B. A core vertex (on a large edge) loses at least two possible ordinary neighbors to the large edge. Let t be the number of outside vertices. We need color the residual ordinary graph with n−2 fresh colors. For every case below there are at most two vertices at degree n−2 and no larger degrees.

* **t=0:** All core degrees are at most n−3.
* **t≥4 even:** Two distinct perfect matchings of the outside clique use the reserved colors, leaving every outside degree at most n−3. Such matchings come, for example, from the round-robin factorization.
* **t≥3 odd:** Two distinct near-perfect matchings of the outside clique have different unmatched sites. On the labels mod t, use the endpoint-sum matchings of colors 0 and 1; each has the single unmatched site solving 2x=color. Exactly two outside sites may remain at n−2. No outside-to-core contact is needed, even if no core site can take either color.
* **t=2:** Use one reserved color on the outside pair. Both outside sites can remain at n−2.
* **t=1 with a private core site:** Attach the outside vertex to that site, using the reserved color absent at the site. This creates just one degree-n−2 vertex.
* **t=1 without a private core site:** Use [Fermat's zero-private four-color attachment](https://github.com/eliottcassidy2000/math/commit/746a503ff1ec364879c71c987c75f89ff0c37b88). Briefly, recolor one hub from each bank in a separate new reserved color, giving four colors. A core vertex belongs to two large edges, hence already excludes at least four ordinary neighbors. The two old colors each have at least three eligible core vertices (on the recolored hub); each new color has at least six outside its hub because its bank has at least three hubs of size at least three. Greedily give the sole outside vertex one contact in each of the four colors, in that order, always with a different core endpoint. Every residual degree is then at most n−5, so Vizing uses at most n−4 fresh colors.

For comparison, the unrestricted [Kang–Kelly–Kühn–Methuku–Osthus theorem](https://annals.math.princeton.edu/2023/198-2/p02) applies for sufficiently large n. The argument above is elementary modulo the two Vizing theorems and is independent of that asymptotic result.

## Extension beyond bipartite intersections

More generally, suppose a k-coloring of the large-edge intersection graph is available and every core vertex excludes at least k ordinary neighbors. If t is odd and t≥k, color k near-perfect outside matchings. For each reserved color eligible at some core site, attach its unique unmatched outside site to any such eligible site. These attachments cannot conflict across matchings, because the unmatched outside sites are all different. If at most two colors have no eligible core site, the residual graph has at most two vertices at degree n−k and no larger degrees. The same rule finishes with n colors. For even t≥k+1, k distinct perfect matchings finish without attachments.

## Exact replay of the two-color degree certificate

The replay covers 13,078 small charts with part sizes through 3, several private counts per hub, and t through 9 in the two-color branches. The t=1 zero-private branch is explicitly excluded from this replay and covered by Fermat's separate test.
```javascript
console.log((function(){

let checks=0;
for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)for(let h=1;h<2**(a*b);h++){
 const edges=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(h>>(i*b+j)&1)edges.push([i,a+j]);
 const deg=Array(a+b).fill(0);edges.flat().forEach(v=>deg[v]++);
 if(deg.includes(0))continue;
 for(let phase=0;phase<4;phase++){
  const privateCounts=deg.map((d,i)=>Math.max(0,3-d)+(phase===1?1:phase===2?i%2:0));
  const core=[...edges];privateCounts.forEach((p,i)=>{for(let j=0;j<p;j++)core.push([i])});
  for(let t=0;t<=9;t++){
   if(t===1&&!privateCounts.some(Boolean))continue;
   const n=core.length+t, degree=core.map((L,i)=>t+core.filter((K,j)=>j!==i&&!K.some(x=>L.includes(x))).length);
   const d=Array(t).fill(n-1);
   if(t===1){
    const j=core.findIndex(L=>L.length===1);degree[j]--;d[0]--;
   } else if(t===2)d.fill(n-2);
   else if(t>=3) {
    // Round-robin with one dummy for odd t.
    const m=t%2?t:t-1;
    for(let c=0;c<2;c++){
     const seen=new Set();
     for(let i=0;i<m;i++){const j=(c-i+m)%m;if(i<j){seen.add(i);seen.add(j)}}
     if(t!==m){const v=Array.from({length:m},(_,i)=>i).find(i=>!seen.has(i));seen.add(v);seen.add(m)}
     for(const i of seen)d[i]--;
    }
   }
   const D=[...degree,...d];
   if(D.some(x=>x>n-2)||D.filter(x=>x===n-2).length>2)throw Error(JSON.stringify({a,b,h,t,D}));
   checks++;
  }
 }
}
return checks;
})());
```
