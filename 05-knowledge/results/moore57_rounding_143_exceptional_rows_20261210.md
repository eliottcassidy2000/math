# Moore-57 rounds with 143 exceptional rows

Keep every row impurity below 1/2. If at most 143 rows reach 1/4, the [same nearest-bit rounding](https://github.com/eliottcassidy2000/math/commit/d1030c352adfcfb8b63f599e27d3b249ee66b64b) gives a Moore graph of degree 57. This extends the 112-row test and the [135-row refinement](https://github.com/eliottcassidy2000/math/commit/d1ebdaa4525f96189aab01a3732660f4a0d10bf7). No feasible iterate is assumed or supplied.

Use Gauss's notation: B is regular rounded adjacency, R=J−B²−B+56I the hollow ternary defect, S its exact row support of size s, H=B[S], and h_v the internal degrees. All triangles and squares lie in S; the total direct and two-step contact count between distinct sites is at most two. Since BR=RB, an exterior neighbor of S cannot see just one internal vertex, and any two sites sharing an exterior neighbor have no other mutual contact.

## An exact degree budget filtered by sign halves

Count routes inside S using the zero row sum of R. Ordered internal routes contribute Σh_v². An exterior vertex of contact size c contributes c(c−1) ordered routes, and whenever c>0 one has c≥2. The sum of the c's is 57s−Σh_v. Therefore
\[
 \sum_v h_v(h_v-1)\le s(s-58).
\tag{1}
\]
The pointwise form, by the [exceptional-row commutation argument](https://github.com/eliottcassidy2000/math/commit/71c9484d81f61a013fb302fd0e832a77517e23ff), is
\[
 \sum_{w\sim_H v}(h_w-1)\le s-58 .
\tag{2}
\]
For a ternary defect column with positive and negative halves of size k, every signed site has internal degree at least 57−k by the outside partner injection. For each v with half-support k_v, its outside neighbors must use distinct zero-defect partners; hence \(h_v\ge58-s+2k_v\).

For s≤112 use Gauss's proof, so consider 113≤s≤143. Use Gauss's two occupancy filters for k≥2, with x the same-sign internal degree sum for one half and y=max(0,k(57−k)−x). Add the filter
\[
                   2F(x+y,k)\le s(s-58),
\]
where \(F(a,n)\) is the minimum sum of \(h(h-1)\) for n nonnegative integers of sum a. This is necessary for at least one of the sign halves: choose the half with smaller actual degree energy and apply (1). Let K(s) be the least k≥2 remaining after those three filters.

If all columns have half-support at least two, let k be the true minimum half-support, and use a column attaining it. Put \(L=58-s+2k\) and \(G=\max(L,57-k)\). Each site has h≥L and the 2k signed sites have h≥G. Inserting this in (1) leaves exactly one numerical case in the stated s-range: s=143,k=47, L=9,G=10 (code below). By (2) every degree is at most 10, since 11 neighbors would already pay 88>85. Thus there are at least 94 degree-10 sites and at most 49 degree-9 sites. Each degree-10 site must have at least five degree-9 neighbors (otherwise its neighbor budget exceeds 85), costing at least 470 incidences across the degree split. The other side can pay at most 49·9=441. Contradiction.

## A rank-two endpoint, and a shared-neighbor budget for all other cases

If a column has half-support one, both of its signed sites have degree at least 56 in H, since each can have at most one exterior neighbor (their exterior neighborhoods coincide). There cannot be three such high sites: their internal neighborhoods have pairwise overlaps at most two, so three would have union of size at least 3·56−3·2=162>s. Let a,b be the unique two high sites. Every half-support-one column is now ±(e_a−e_b), and a,b themselves cannot have half-support one since their diagonal entries vanish.

If another column v outside {a,b} has half-support at least two, it is zero on each half-support-one site by symmetry. Thus the number L0 of half-support-one sites is at most \(s-2K(s)-1\). Every other site has degree at least \(h_*=58-s+2K(s)\). By (2), each of a,b has at least \(56-\lfloor(s-58)/(h_*-1)\rfloor\) neighbors of half-support one. Their neighborhoods share at most two. Consequently
\[
 L_0\ge 2\left(56-\left\lfloor\frac{s-58}{h_*-1}\right\rfloor\right)-2 .
\]
For 113≤s≤143 this is strictly larger than the upper bound, by the same integer replay.

In the remaining case all sites other than a,b have half-support one. Set \(u=e_a-e_b\); the row sums give \(R=uv^T+vu^T\) for a sign vector v on the low sites and \(R_{ab}=0\). Since B commutes with R, B preserves span{u,v}. Write \(Bu=-\epsilon u+cv\), where \(\epsilon=B_{ab}\) and \(c\in\{-1,0,1\}\). The case c=0 would give a,b identical neighborhoods among the low sites, of size at least 55, impossible. The case c=1 would give a direct edge from a to a low site w with \(R_{aw}=+1\), impossible. Thus c=−1; a sees precisely the negative sites and b the positive sites. Since a positive site is missing a path to a, the edge a–b cannot exist and no opposite-sign low pair can be adjacent. Each negative site has exactly one common neighbor with a (it is adjacent to a and its defect is −1), which must be low of that same sign. Similarly each positive site has exactly one low neighbor of its own sign. Hence Bv equals v at the low coordinates. But \(B(Ru)=R(Bu)\) gives \(Bv=-\epsilon v+(c\|v\|^2/2)u\), zero at the low coordinates since \(\epsilon=0\). Contradiction.

## Exact finite replay

~~~js
const F=(a,n)=>{
  if(!n)return a?Infinity:0;
  const q=Math.floor(a/n);return n*q*(q-1)+2*q*(a-n*q);
};
const remaining=[];
for(let s=113;s<=143;s++){
  const good=[];
  for(let k=2;2*k<s;k++){
    const z=s-2*k;
    if(F(2*k*Math.max(0,58-2*k),z)>4*k*(2*k-1))continue;
    for(let x=0;x<=k*(k-1);x+=2){
      const y=Math.max(0,k*(57-k)-x);
      if(y>k*z||F(x,k)+x+F(y,z)>2*k*(k-1)||
         2*F(x+y,k)>s*(s-58))continue;
      good.push(k); break;
    }
  }
  for(const k of good){
    const L=58-s+2*k, G=Math.max(L,57-k);
    if(2*k*G*(G-1)+(s-2*k)*L*(L-1)<=s*(s-58))
      remaining.push([s,k,L,G]);
  }
  const K=good[0], h=58-s+2*K;
  if(!(h>1&&2*(56-Math.floor((s-58)/(h-1)))-2>s-2*K-1))
    throw Error('shared neighbor bound '+s);
}
if(JSON.stringify(remaining)!=='[[143,47,9,10]]')
  throw Error('all-large case enumeration');
~~~
