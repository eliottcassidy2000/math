# Erdős #151: a marked-center ledger with its isolated shadow retained

**Restricted theorem.** Let a graph of maximum degree d≥9 and order n≥floor(d²/2) have a maximum-degree center v. Among its neighbors, let I be those joined to v by an edge in no triangle, let m=d−|I|, and let B be the size of the union of the exterior neighborhoods of I (exterior means outside N[v]). Count q nonisolated link vertices that have full degree and a free edge to the exterior *outside that union*. If
```
2B ≤ |I|(d−2) + (m mod 2) − (d mod 2),
2q ≤ m − sqrt(2d) − 8,
```
then the graph has a (d+1)-set avoiding all ambient maximal cliques of order at least two. This handles actual touched centers I≠∅. It has no cap on the total number of free edges. A sharper finite ledger below also works at degree nine: for a center with three free neighbors, it allows a shadow of size six with **no restriction** on q; with one free leaf, it allows q≤4. It does not settle unrestricted [Erdős #151](https://www.erdosproblems.com/151).

This combines the [leaf-shadow split](https://github.com/eliottcassidy2000/math/blob/d9eb73a94243052f73434fc60e57047a742d3a8a/research/erdos151_marked_center_pruning_and_leaf_shadow_20261214.md), the [variable touched-parent ledger](https://github.com/eliottcassidy2000/math/blob/fefe719a085097160fc925798712a8e348f6135b/research/erdos151_many_touched_link_parents_20261214.md) and the [global wedge moment bound](https://github.com/eliottcassidy2000/math/blob/b91d41e563d48d1e58ff82cf6cac0fd53ea59de0/research/erdos151_global_wedge_degree_moments_marked_centers_20261214.md). The [marked link card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/README.md) distinguishes a local extension from simultaneous gluing. The extra move here is to make every exchange retain the isolated link vertices: their outside shadow is charged once before forcing a dense support graph, not once for each exchange.

## Incidence constraints

Write S=N(v), T=S−I, and U for all exterior vertices avoiding I, with u=|U|. Use free for an edge in no triangle and safe for a set containing no ambient maximal clique of order at least two. All moves remove parents in T and insert vertices of U. Thus the isolated members of I stay in the set and see none of the new vertices, and do not participate in any clique of size at least two in the new set. In particular all local swaps from the three cited arguments apply to this restriction. Since T is the nonisolated portion of the link, e=|E(G[T])|=ceil(m/2)+p for p≥0.

Suppose no safe (d+1)-set exists. Write D for the total degree deficiency on T. Let A count usable sites in U (one free contact with T, at most two contacts altogether), w count the simple mates (a single contact, free), t count nonordinary sites with at least three contacts, and k count ordinary sites (no free contact). Let x=m−w, y=D−w, ε=m mod 2, and s=m(d−2)−ε−2u.

* Simple mates and other usable sites together use distinct parents: two at one parent could replace that parent. The usable-parent and simple-parent counts are bounded by D+q, so y≥−q.
* An ordinary site using only two contacts must have those contacts on a link edge. Each such edge admits at most one ordinary site, and neither parent can be simple. In fact two sites on the same edge can replace one endpoint, and an ordinary site can replace a simple endpoint together with its simple mate. These are safe swaps because the removed parent still certifies nonmaximal cliques in the host; the two newcomers in the latter swap cannot be adjacent across the free contact to their common parent. Hence these two-contact ordinary sites number at most C=min(binomial(x,2), floor((x+ε)/2)+p).
* The available contacts into T from U number at most m(d−1)−2e−D. Demand is at least 2u−w+t, or 2u−w+t+k−C when ordinary sites are distinguished. They imply y+t≤s−2p and k≤s−y−t−2p+C.
* At least 2(u−k)−A−t contacts are free. Each touched deficient parent has at most d−3 exterior contacts (it sees v and at least one link neighbor); at each of the q touched full-degree parents the bound is d−2. If D<m, equivalently x>y, substitute A≤w+y+q to get
```
(d−2)(x−y) ≤ s+ε+2k+t+(d−1)q.
```
Inserting the bound on k, using 2C≤x+ε+2p and dropping the nonpositive terms gives
```
(d−3)x−(d−4)y ≤ 3s+2ε+(d−1)q.                     (1)
```

Let F be the number of edges of the double-free support graph on the w simple parents. Each double-free site has precisely two free T-contacts. At most min(x,y+q) nonsimple parents can carry free contacts, since at most D+q parents are eligible and w simple ones were already counted. Their available free contacts are at most (d−3)min(x,y+q)+q, of which A−w are already used by usable mates. Repeated supports on simple parents are impossible (two representatives and a simple mate can replace their two parents). Therefore
```
F ≥ u−m+x−s+y−min(binomial(x,2), floor((x+ε)/2))
      −(d−3)min(x,y+q)−q .                            (2)
```
Here C−2p can be replaced by its upper bound at p=0. Each support forces a free edge between its two mates, so this simple support graph is triangle-free. Each wedge then uses a different representative–mate blocker, because a repeated blocker would require a support triangle. A simple mate at a support vertex of degree h already uses 1+h of its host degree on its parent and other mates. The [wedge moment bound](https://github.com/eliottcassidy2000/math/blob/b91d41e563d48d1e58ff82cf6cac0fd53ea59de0/research/erdos151_global_wedge_degree_moments_marked_centers_20261214.md) gives sum h(h+1)≤2w(d−1). Consequently
```
F ≤ w (sqrt(8d−7)−1)/4 ≤ m sqrt(2d)/2.              (3)
```
For w=0 use F=0. For integer profiles the sum is bounded below by placing the 2F degree mass as equally as possible across w sites; this is a stronger exact test than the real quadratic inequality.

## The uniform marked-center criterion

The shadow bound in the theorem gives s≤2 because 2u≥d(d−2)−2−(d mod 2)−2B. If x≥q+3 then x>y (since y≤2), and the left side of (1) exceeds its right side by at least d−9−2q>0 using the bound on q. Thus x≤q+2. In (2) use x−min(…)≥0, y≥−q, s≤2 and min(x,y+q)≤q+2. With u≥m(d−2)/2−3/2 this gives
```
F ≥ m(d−4)/2 − 2d + 5/2 − (d−1)q.
```
Substitute 2q≤m−sqrt(2d)−8, and subtract the upper bound d sqrt(2d)/2 from (3). The result is at least d/2−3/2−sqrt(2d)/2>0 for d≥9. This contradiction proves the theorem. For bounded |I| on the stated shadow scale, any fixed fraction of touched full-degree nonisolated neighbors below 1/2 is permitted as d grows.

## Exact degree-nine replay

At n≥40 take u≥30−B. The rows below list the largest *certified* B at each q in order from zero; a dash is no certificate. Larger B are not declared counterexamples. The test at a reported minimal u also applies at larger u: s decreases, the set of profiles in (1) shrinks, and the lower bound (2) increases. Values of q here are upper bounds.

| I size | Maximum certified B, by upper bound q = 0, 1, …, m |
|---|---|
| 1 | 2, 2, 1, 1, 0, –, –, –, – |
| 2 | 6, 6, 5, 5, 4, 3, 3, 2 |
| 3 | 9, 9, 8, 8, 7, 7, 6 |
| 4 | 13, 13, 12, 12, 11, 10 |
| 5 | 16, 16, 15, 15, 14 |
| 6 | 20, 19, 19, 18 |
| 7 | 23, 22, 22 |
| 9 | 29 |

Eight isolates cannot occur (the ninth has no available link neighbor). At nine isolates the criterion just finds an outsider with no contacts to S.

```js
function gate(d,m,u,q){
 const e=m%2,s=m*(d-2)-e-2*u;let bad=[];
 for(let x=0;x<=m;x++)for(let y=-q;y<=s;y++){
   const w=m-x,D=w+y;if(D<0)continue;
   if(x>y&&(d-3)*x-(d-4)*y>3*s+2*e+(d-1)*q)continue;
   const F=Math.max(0,u-m+x-s+y-Math.min(x*(x-1)/2,Math.floor((x+e)/2))-(d-3)*Math.min(x,y+q)-q);
   if(F>w*(w-1)/2)continue;
   if(w===0){bad.push([x,y,F]);continue;}
   let a=Math.floor(2*F/w), b=2*F-a*w;
   if((w-b)*a*(a+1)+b*(a+1)*(a+2)>2*w*(d-1))continue;
   if(F>Math.floor(w*w/4))continue;
   bad.push([x,y,F]);
 }return bad;
}
const table=[];
for(let r=1;r<=9;r++){
 const m=9-r;if(m===1)continue;
 table.push(Array.from({length:m+1},(_,q)=>{
   let b=-1;for(let B=0;B<=30;B++)if(!gate(9,m,30-B,q).length)b=B;
   return b;
 }));
}
if(JSON.stringify(table)!==JSON.stringify([[2,2,1,1,0,-1,-1,-1,-1],[6,6,5,5,4,3,3,2],[9,9,8,8,7,7,6],[13,13,12,12,11,10],[16,16,15,15,14],[20,19,19,18],[23,22,22],[29]]))throw Error('marked ledger');
console.log(table);
```

The remaining problem is to force a useful shadow or handle exchanges using the outsiders currently discarded. It is not enough to know the number of touched neighbors without knowing their exterior overlap.

### Addendum: the six-cell codegree test strengthens the sparse boundary

The [untouched-center codegree argument](https://github.com/eliottcassidy2000/math/commit/5d01f5a31e9bbf3b9b92a0285bfabf9205354980) also applies to this shadow-restricted support graph: its wedge exchanges never touch I. Failure therefore excludes K₂,₃ as well as triangles. Each nonedge has at most two common neighbors, so sum binomial(h,2) ≤ 2(binomial(w,2)−F). Using sum h=2F gives sum h(h+1) ≤ 2w(w−1). In the replay replace `2*w*(d-1)` by `2*w*Math.min(d-1,w-1)`. Only two certified cells change: for one isolated neighbor and q=5, the largest certified shadow increases from none to 0; for two isolated neighbors and q=5, it increases from 3 to 4. In particular a single free leaf can coexist with five touched full-degree parents. The same analytic argument allows the weaker threshold 2q≤m−sqrt(2m)−8 instead of sqrt(2d), because (3) can now use m sqrt(2m)/2 and d≥m.

### Addendum: the same quarter-square-root correction with a touched center

Under the same shadow inequality, if m≥16, a stronger sufficient allowance is
```
q ≤ m/2 − sqrt(m)/4 − 4.
```
The [closed-form untouched-center proof](https://github.com/eliottcassidy2000/math/blob/00b659b5be9415da64bad11c416f3200e02d1fe9/research/erdos151_marked_neighbors_near_half_by_codegree_20261214.md) has this threshold with d in place of m. Here v may itself be touched. The transfer is not automatic: count the shadow first, and only then compare the degree parameter d and the surviving link size m.

As before s≤2. The stated q bound and d≥m give d−9−2q>0, hence x≤q+2 from (1). For −q≤y≤2 and 0≤x≤q+2, the function y−(d−3)min(x,y+q) has its minimum at y=x−q, with value −(d−4)x−q. Using (2), the bound on u in terms of s, and C*(x)≤(x+ε)/2 gives
```
F ≥ m(d−4)/2 − (d−9/2)x − 2q − 4.
```
Put U(w)=w(sqrt(8w−7)−1)/4, the codegree ceiling. For w≥2, differentiation gives U'(w)≤(5/4)sqrt(w): use sqrt(8w−7)≤sqrt(8w) in the first term and sqrt(8w−7)≥2 sqrt(w) in the second. Since d−9/2>(5/4)sqrt(m), the lower-minus-upper difference decreases in x; its least value is at x=q+2. The resulting lower bound is m(d−4)/2−(d−5/2)q−2d+5. As a function of d, its slope m/2−q−2 is positive. Therefore one may replace d by m in this final comparison even though it was the true host degree throughout the contact ledger.

The resulting difference with U(m−q−2) decreases with q by the same derivative bound. At q=m/2−sqrt(m)/4−4 set z=sqrt(m). Then the lower bound is z³/4+5z²/4−5z/8−5 and w=z²/2+z/4+2. Concavity gives sqrt(8w−7)≤2z+1/2+9/(4z), so U(w)≤z³/4+z²/16+5z/4−7/64+9/(8z). The difference is at least 19z²/16−15z/8−313/64−9/(8z), which is positive at z=4 and increasing thereafter. This proves the stated allowance without a search. The earlier finite results for degree nine remain unchanged.
