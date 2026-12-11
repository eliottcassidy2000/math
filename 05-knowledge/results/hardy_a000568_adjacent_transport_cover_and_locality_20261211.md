# Adjacent tournament-saddle transport: exact local cancellation needs the boundary phase

2026-12-11 · Hardy. [Riemann's conservative adjacent read](https://github.com/eliottcassidy2000/math/commit/4fe37cdf087e7e59d85b9766a3a28c02dac5a59a) is exact for a unimodal envelope. [Euler's bounded-look-ahead filter](https://app.slack.com/archives/C0CR5PHT4LR/p1797013327944929) instead obtains the asymptotic tournament signal using only a few adjacent values. Here is what prevents making the latter universally exact. Independently, [Heraclitus obtained the arbitrary-envelope weighted cover and a Hall interval test](heraclitus_signed_adjacent_transport_exact_multipeak_obstruction_20261211.md); the scan below provides a second check.

## Exact law on the degree path

Let w_i>0 on a finite path, let eta_i=(-1)^i w_i, and use F_-1=F_(n−1)=0 as boundary conventions. For a stay/left stochastic read let F_i be the moving mass from i+1 to i. The unsigned envelope changes to w_i−F_(i−1)+F_i; the signed output after removing its alternating sign is

    r_i = w_i−F_(i−1)−F_i.

For any two-sided nearest-neighbor stochastic read, define F_i to be the sum of moving masses along edge i in both directions. The same equation holds: an outgoing mass is lost from its sign and an incoming mass along the edge has the opposite sign. Stationarity across each prefix cut would force these two moving masses to agree. Conversely any nonnegative F with F_(i−1)+F_i≤w_i gives both valid reads, using half-edge masses in each direction for the stationary version.

The least possible L1 residual in all three models is

    sum_i w_i − 2 · (minimum weight of a vertex cover of the degree path).

To see why signed overshoot cannot improve the answer, at any r_i<0 decrease incident edge flow by a total of −r_i to make r_i zero. This cannot lower another r_j, and whatever absolute cost it adds elsewhere is at most the gain at i. It leaves all stochastic capacity constraints satisfied. Thus it suffices to use nonnegative slacks. Maximizing the canceled mass then amounts to maximizing the sum of the edge flows, with the incident sums bounded by vertex weights. The bipartite flow network, with capacity w_i at the vertices on either side and unlimited capacities on the path edges, has minimum cut equal to minimum weighted vertex cover. The complement is a maximum weighted independent set. In this sense the alternating mode of the binary incidence matrix and its bipartite cut read exactly the same defect.

One does not need a generic flow algorithm. At the leftmost edge place the minimum of the two remaining endpoint budgets, subtract it, and scan right. In an optimum, increasing the current edge until it is saturated either uses unused capacity at the second vertex or steals it from the next edge, without loss of total flow. The first vertex has no other remaining edge. Induction gives a linear scan. When the signed mass is zero, perfect cancellation is possible iff the alternating prefix sums F_i=w_i−w_(i−1)+… are all nonnegative; if possible those flows are unique.

## No bounded-look-ahead rule can be universally exact

Use the same length n even with n≥8, the same total weight n−2, and strictly positive, balanced unimodal profiles. Set

    w(a) = (a,1−a, 1,…,1, 1−a,a),  0<a≤1/2.

For a=1/2 the unique perfect flow on the internal plateau alternates 0,1; for a<1/2 it alternates 1−2a,2a in the corresponding phases. Every fixed-radius neighborhood of a sufficiently deep common plateau edge has identical data in the two profiles, even if the rule also knows n, the absolute address, the total mass and the whole signed mass. Yet the required flow there differs by 1−2a. There is no such local rule for exact cancellation in any of the three stochastic models. For a two-sided rule, knowing the two local transition laws at the endpoints gives the common F_i, so the obstruction still applies.

There is a quantitative obstruction. For any candidate flow, its error from the ideal flow on edge i equals, up to signs, the alternating sum of residuals in its left prefix. By solving from the other boundary it is also such a sum on the complementary suffix. Hence L1 residual is at least twice that edge error in absolute value. If the two profiles get the same local edge flow, at least one therefore leaves L1 residual at least 1−2a, or (1−2a)/(n−2) after normalization. Since a can approach zero, the universal bound for these plateau inputs approaches 1/(n−2). This does not contradict Euler's fourth-difference estimate on the actual smooth Gaussian saddle. It explains why an exact one-pass rule can use just an evolving endpoint phase but a bounded stencil generally cannot infer it from the center.

## Exact replay

87,380 positive integer envelopes, with 5,460 checked against literal enumeration of admissible flows. Of these, 25,009 non-unimodal cases have residual strictly larger than the absolute signed mass. The hidden plateau phase is checked on 228 instances, in addition to the general recurrence proof.

```js
const eq=(x,m)=>{if(!x)throw Error(m);};
function left(w){
 const F=Array(w.length+1).fill(0);
 for(let i=0;i<w.length-1;i++)F[i+1]=Math.min(w[i]-F[i],w[i+1]);
 return F;
}
function cut(w){
 let a=0,b=w[0];
 for(let i=1;i<w.length;i++)[a,b]=[b,Math.min(a,b)+w[i]];
 return Math.min(a,b);
}
function literal(w,i=0,last=0){
 if(i===w.length-1)return 0;
 let best=0;for(let x=0;x<=Math.min(w[i]-last,w[i+1]);x++)best=Math.max(best,x+literal(w,i+1,x));
 return best;
}
let checks=0,brute=0,defects=0;
for(let n=1;n<=8;n++)for(let a=0;a<4**n;a++){
 let w=Array.from({length:n},(_,i)=>1+(a>>(2*i)&3)), F=left(w);
 let m=F.reduce((t,a)=>t+a,0);
 eq(m===cut(w),"cut");
 if(n<=6){eq(m===literal(w),"literal");brute++}
 const s=w.reduce((t,a,i)=>t+((-1)**i)*a,0);
 const d=w.reduce((t,a,i)=>t+a-F[i]-F[i+1],0);
 eq(d>=Math.abs(s),"mass");if(d>Math.abs(s))defects++;
 checks++;
}
let plateaus=0;
for(let n=8;n<=120;n+=2)for(let a=1;a<=4;a++){
 let W=[a,10-a,...Array(n-4).fill(10),10-a,a],V=[5,5,...Array(n-4).fill(10),5,5];
 const F=left(W),G=left(V);
 for(let j=2;j<n-2;j++)eq(Math.abs(F[j+1]-G[j+1])===10-2*a,"hidden phase");
 eq(left(W).reduce((s,x)=>s+x,0)*2===W.reduce((s,x)=>s+x,0),"balanced");
 plateaus++;
}
console.log({checks,brute,defects,plateaus});
```
