# The first primitive higher-way donor mass obstruction

The [binary meet census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1ffaef4512eaa032a75b203ea1522c66f79b7a22/sources/bombieri-lang-donor-arc-mass-first-meet-failure-period-two.md) and [simultaneous cap classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5fcc2c67f3c12908b17f9c93cfc6fa0c65ac2a25/sources/bombieri-lang-minimum-order-all-simultaneous-arc-mass-caps.md) lead to a higher intersection test. A primitive k-way witness consists of k admitted carry supports whose intersection is rejected, but every nonempty proper subfamily has admitted intersection. This is minimality inside a witnessing family, not a claim of global closure for smaller families.

For base B≥3 and 2≤k≤B−1 in simple strong period-two affine charts at span B, the sharp order is **B+k+2**. At that order the least number of directed arcs is **(k+1)B+k+2**, attained by a unique carrier up to isomorphism. The least physical mass cap at that order is **k(B+1)** and is attained on the arc-minimal carrier. At B=4, k=3 the answer is **9 vertices, 21 arcs, mass cap 15**. The three lifts in this witness retain two out of three negative carries each. Every pair retains one, and only the full triple loses them all.

## Forced wiring

Write X for the full intersection and X_i for the intersection omitting member i. The differences X_i minus X are pairwise disjoint and each lowers mass from X. So k distinct vertices must have negative weight w_v=B outdeg(v)−indeg(v). Each such vertex needs ≥B+1 incoming arrows. Below order 2B+2 negatives are confined to one shore. At or below B+k+2 the candidate splits with negatives alone on that shore have only k vertices on it, one outgoing arc per negative, and at least B+1 vertices opposite, contradicting strong connectivity. This forces k+1 by B+1 at the minimum order. There are exactly k negative vertices N, each with all incoming arcs and one outgoing arc, hence weight −1. The remaining small-shore vertex p has outdegree o≥B+1−k, indegree i≥1, weight P=Bo−i≥B−1. Each right vertex has positive weight (it sends to every negative).

The arc floor sums k(B+1) into negatives, k out of negatives, at least B+1−k out of p, at least one into p. At equality, the negatives have distinct targets, p points to the other right vertices, and exactly one target points to p (otherwise the negatives could never reach p). This is indeed strong with period two: reciprocal pairs exist, any right vertex reaches every negative, and the negatives reach p via its incoming target. Its type does not depend on which target is distinguished.

## All primitive-meet caps at the minimum order

Let M=k(B+1)+i, E be the number of arcs, and let (a,b) be the phase digits on the small and large shore in 0,…,B−1. The full cap list on each board of minimum order with k negatives:

- Phase (0,b), 1≤b≤B−1: bM−1 and bM+P−1.
- Phase (1,0): BE−(M−k+1) and BE−(M+P−k+1).
- Other phases: none.

At span B the carries are binary (iterate the label equation around a directed cycle to bound its scalar by B/(B−1)). For phase (0,1), any small-shore subset alone is feasible, and each right carry forces all negatives because all its outgoing arrows to negatives must fit the span. If b≥2, right carries are simply prohibited. The k disjoint negative differences X_i minus X must each contain exactly one negative and no positive, because there are exactly k negatives, each of weight −1, and all other weights are positive integers. The full intersection X avoids all negatives and cannot include any right carry. Thus X is empty or {p}; the cap must be mass(X)−1. The witnessing family contains X plus N minus one distinct negative in each member. No member can add a right carry. When X is empty, no member can add p because P≥k. So these witnesses are unique up to ordering for each cap.

To handle (1,0), take carry complement and replace all labels x by B−x. This converts a low cap into a high threshold on (0,1) and meets to joins. In the transformed primitive join, the total union Y exceeds each leave-one-out union by exactly one distinct negative. All negatives belong to Y; no right can belong to Y, since it would then also belong to each leave-one-out union, conflicting with the missing negative. Consequently Y=N or N plus p; the only high thresholds are mass(Y)+1. Witness with the k singleton negatives, each with or without p according to Y. Taking complements gives the two stated low caps. Their smaller value is BM−1 because E=M+k+o. Thus the global minimum cap at this order is M−1≥k(B+1).

In phase (0,0) or (1,1), strength and the equal phase implications leave only constant supports. If the small-shore digit is ≥2, no negative carry is possible. For (1,b) with b≥2 right carries cannot occur and the digit-one small-shore arcs then forbid all small-shore carries. This exhausts the phases.

## Replay

The script checks every nonempty subfamily of all four types of witnesses on the sharp carrier (and all higher forward phase digits). It computes the physical arc labels directly rather than using the mass formula. The bound and classification above are analytic.

```js
for(let B=3;B<=9;B++)for(let k=2;k<B;k++){
 const p=k,R=Array.from({length:B+1},(_,j)=>k+1+j),E=[];
 for(let i=0;i<k;i++){E.push([i,R[i]]);for(const r of R)E.push([r,i]);}
 for(const r of R.slice(k))E.push([p,r]); E.push([R[0],p]);
 if(E.length!==(k+1)*B+k+2)throw Error("arcs");
 const N=(1<<k)-1,M=k*(B+1)+1,P=B*(B+1-k)-1, all=(1<<(B+k+2))-1;
 function mass(s,a,b){
  const L=E.map(([u,v])=>(u<=p?a:b)+B*((s>>u)&1)-((s>>v)&1));
  if(L.some(x=>x<0||x>B))throw Error("span");
  return L.reduce((c,x)=>c+x,0);
 }
 for(let x of [0,1<<p]) for(let b=1;b<B;b++)for(let j=1;j<=N;j++){
  const cap=b*M+(x?P:0)-1, reverse=B*E.length-(M+(x?P:0)-k+1);
  if((mass(x|(N^j),0,b)<=cap)!==(j!==N))throw Error("forward");
  if((mass(all^(x|j),1,0)<=reverse)!==(j!==N))throw Error("reverse");
 }
}
```

This is an affine donor result, not the Lean coefficient gate. The surviving information is the **named negative coordinate missing from each lift**: pair counts do not replace the common set intersection. The next boundary is k=B, where opposite-shore negatives can coexist for the first time at the proposed order and the minimum-wiring argument no longer applies.
