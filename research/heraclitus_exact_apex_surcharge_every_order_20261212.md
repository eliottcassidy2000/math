# Exact worst apex-flip surcharge at every order

This sharpens the [additive overhead bound and one extremal residue class](https://github.com/eliottcassidy2000/abstract-structures/commit/3e843bb0e6941d27f6fcf275d1258101a5a64ff4). Use the [apex-only distance formula](https://github.com/eliottcassidy2000/math/commit/df66816f98bf8535a0fa6d8d726d26f416b1fdf3) for labeled near-regular boards with a fixed high/low partition. For 2m vertices, m≥2, the exact maximum of move distance minus the number of differing arcs is
```
2 floor((4m−2)/9) − 2·1_{m≥12 and m≡3 (mod 9)}.
```
The exception is a real obstruction at each such order, not just a failure of a construction. At m=3 the one-shore construction still attains the old bound.

## Upper bound refined to complete component slots

Delete a minimum vertex cover of the buffer graph of locked (single-shore) disagreement components. Let a,b be the numbers of uncovered high and low components. The surcharge is 2(a+b). If one shore is empty then a+b≤floor(m/3). Otherwise their physical counts h_0,l_0 obey h_0+2l_0≤2m−1 and 2h_0+l_0≤2m−1 by the previous outdegree argument: no legal arc goes from the first locked high set to the locked low set. Each locked component has at least three vertices. Plugging in h=3a≤h_0 and l=3b≤l_0 preserves the inequalities. For fixed t=a+b the best integer split is balanced, so
```
3[t+ceil(t/2)]≤2m−1.
```
The largest even t satisfies 9(t/2)≤2m−1. The largest odd t=2j+1 satisfies 9j+6≤2m−1. Equivalently, writing 2m−1=9j+r, r∈{0,…,8}, this yields 2j+1 iff r≥6; the old floor bound allowed it already at r=5. That happens precisely at m≡3 mod 9. Comparing with floor(m/3) leaves exactly the exception stated. Values t≤1 are handled by the one-shore construction.

## Every feasible two-shore slot count is realizable

Choose h,l positive multiples of three satisfying the two inequalities, and designate locked groups A,B of those sizes within the high and low shores. Write C,D for the other high and low vertices, of sizes c=m−h,d=m−l. Prescribe every A–B arc as B→A and prescribe disjoint cyclic triangles partitioning A and B. We show there is a near-regular orientation extending all those prescriptions, with no oddness condition on h/3 or l/3.

Temporarily permit fractional orientations on other edges (the two direction weights sum to one). The prescribed triangles have zero net out-minus-in score and all other same-group edges may be half-oriented. After the A–B arcs, the signed *group* demands from the remaining intergroup edges are
```
s_A=h(l+1),   s_B=−l(h+1),   s_C=c,   s_D=−d.
```
The network on the four groups has symmetric capacity |U||V| for each group pair except AB. A signed flow supplying these demands exists precisely when the absolute sum of demands on every cut is at most its capacity, by max-flow/min-cut. Any group flow distributes uniformly over edges of that pair; one half plus half the signed per-edge flow is the outgoing orientation weight. This gives exactly the target degree at every vertex, since each demand is uniform within its group.

Here are all the cut checks up to complements. Singles A,B are the assumed inequalities; singles C,D have enough neighbors. For AB, the demand has absolute value |h−l|≤h+l and the capacity is (h+l)(c+d) with c+d≥1. For AC the demand is hl+m and capacity is m²−hl. Since h+l≤(4m−2)/3, we have 2hl≤2(2m−1)²/9≤m²−m for m≥2. For AD the demand is s=h(l+1)−d. Its capacity minus s is m²+m−h²−l²−h−l, nonnegative: on the polygon h,l≥0, h+2l≤2m−1, 2h+l≤2m−1 the convex function h²+l²+h+l is maximized at a vertex. The axis vertices have nonzero coordinate m−1/2, and the equal vertex is ((2m−1)/3,(2m−1)/3), each giving at most m²+m. In the other direction cap≥d(c+l)≥d≥−s, since l>0.

Finally replace fractional orientations by actual ones: make one node for each unprescribed edge, send one unit from it to its chosen tail endpoint, and specify at each vertex its remaining integral outdegree. The fractional solution is feasible in this bipartite network, so integer max flow supplies an integral one. This keeps every prescribed triangle and every locked cross-arc. Reverse the prescribed triangles to obtain the second board. The only differences are h/3+l/3 locked triangles and their buffer graph is empty. The distance formula attains the target surcharge.

For the one-shore lower bound pack floor(m/3) disjoint triangles in the high shore only. Complete fractionally by half-orienting remaining same-shore edges and giving each high→low edge weight 1/2+1/(2m); integral completion follows by the same edge-node network. This covers the small orders as well.

### A completion consequence beyond triangles

The group-flow argument did not use the shape or size of the prescribed internal triangles, only their zero net out-minus-in degree at each vertex. Therefore under the same two linear budgets, one can simultaneously prescribe **any balanced partial orientation inside each of the four individual groups**, keeping all cross-arcs between the two locked groups directed backward. The unprescribed same-group edges still receive weight 1/2, and integral completion fixes all the prescribed arcs. As a result any specified nontrivial connected Eulerian components supported on the locked shores can be realized as the exact disagreement components by reversing them, even when they have different cycle decompositions. For these assignments the surcharge is twice the number of components, not twice the number of cycles in a decomposition.

[An independent parallel all-order proof](https://github.com/eliottcassidy2000/math/commit/62ef85284b471260e703cef71fa151d49b5bcc08) reduces the full vertex cut tests to endpoints by concavity. The proof here uses a fractional orientation on four group cuts, followed by integral rounding, which also gives the arbitrary balanced-prescription extension.

### Cut replay
The following checks 80,050 feasible h,l configurations through m=150, including all cuts and the integer optimum.
```js
const check=()=>{
let ct=0;
for(let m=2;m<=150;m++){
let best=Math.floor(m/3);
for(let h=3;h<=m;h+=3)for(let l=3;l<=m;l+=3){
 if(h+2*l>2*m-1||2*h+l>2*m-1)continue;
 const n=[h,l,m-h,m-l],s=[h*(l+1),-l*(h+1),m-h,-(m-l)];
 for(let x=1;x<15;x++){
 let S=0,C=0;
 for(let i=0;i<4;i++){if((x>>i)&1)S+=s[i]; for(let j=i+1;j<4;j++)if((i||j!==1)&&((x>>i)^(x>>j))&1)C+=n[i]*n[j];}
 if(Math.abs(S)>C)throw Error(JSON.stringify({m,h,l,x,S,C}));
 }
 best=Math.max(best,(h+l)/3);ct++;
}
let expected=Math.floor((4*m-2)/9)-(m>=12&&m%9===3?1:0);if(best!==expected)throw Error({m,best,expected});
}
return ct;};
console.log(check());
```
