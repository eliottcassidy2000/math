# Exact projective hyperplane multicover in every dimension, with a no-repeat contrast

Extend the [finite projective-plane multicover](https://github.com/eliottcassidy2000/abstract-structures/blob/4437a9a2123eccfb1455a4488a05c4f5d2ba0a8c/concepts/exact-vs-noisy-traces/marked-projective-plane-multicover-all-orders.md). Let v_i=1+q+⋯+q^i. In PG(d,q), a test disagrees with a mark on the points of one hyperplane, and each point must see at least k disagreements. The menu consists of *all* hyperplanes. With repeatable hyperplane types, the sharp cost is
```
τ_d(k) = q k + Σ_(j=1)^d a_j,
where k = Σ_(j=1)^d a_j v_(j−1) is the greedy expansion
in the denominations v_(d−1),…,v_0.
```
For example in PG(3,2), the demands k=1,…,7 need 3,6,7,10,13,14,15 tests. The denomination three is paid by a projective plane of normals, not by three repeated pencils. This is a result about comparison menus, not a reconstruction of prime edges.

## Construction by subspaces in the dual

Take all hyperplanes whose dual points fill a projective j-space. There are v_j such hyperplanes. At a primal point the defining vanishing condition restricts to either the zero functional or one nonzero functional on the j-space's vector space, so the coverage is v_j or v_(j−1). One such block therefore pays v_(j−1) at cost v_j=q v_(j−1)+1. Take a_j copies as prescribed. For any positive k a block contains a full pencil, which may be read first. Together with the [marked multicover theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/f114a81807497a9181e137bd7c55fbd489b39f16/concepts/exact-vs-noisy-traces/marked-binary-multicover-and-fano.md), this yields simultaneously optimal worst-case and clean latency: for s lies on the mark, t on a rival and e flagged erasures, the adaptive cost is s+τ_d(t+1)+e and the fixed cost is τ_d(s+t+e+1), with clean mark latency τ_d(t+1) and worst clean rival latency s+q+1. The claim requires repeatable logical tests as distinct physical comparisons.

## Lower bound: take the complement before applying the incidence bound

View the N tests as a multiset of points in the dual. Every dual hyperplane then contains at least k multiset points. Complete to M copies of every dual point, with M large, and call the new points the complement. It has size M v_d−N. At least M q^d−(N−k) of those points lie **outside every hyperplane**. The incidence form of [the Griesmer–Solomon–Stiffler bound](https://ntrs.nasa.gov/api/citations/19720018557/downloads/19720018557.pdf) yields
```
M v_d−N ≥ Σ_(j=0)^d ceil((M q^d−(N−k))/q^j).
```
For a direct proof of this incidence form, take a hyperplane H with minimum outside multiplicity δ. For any codimension-two space U⊂H, the other q hyperplanes through U each have outside multiplicity at least δ. Points of H outside U count q times in their summed outsides, while points outside H count q−1 times. Thus inside H at least ceil(δ/q) points lie outside every one of its hyperplanes. Induction proves the displayed incidence bound, with the one-point space and its empty hyperplane as base.

Putting D=N−k and canceling the full-space contributions, the bound requires
```
k ≤ Σ_(j=1)^d floor(D/q^j).
```
The greedy construction has D*=Σ_j a_j q^j, and D* is the **least** integer satisfying that inequality. For k>0 let b be the smallest index of a nonzero digit. Below the top digit all digits are at most q; a digit equal to q forces all lower digits to zero, because v_i=q v_(i−1)+1. Thus for j≤b the lower part Σ_(i<j) a_i q^i is zero, and for j>b it is between 1 and q^j. Applying the floor test at D*−1 gives exactly k−b, which is too small. At D* the test is ≥k. Monotonicity excludes every smaller bank. This proof uses the codimension-two pencil partition and duality; for an abstract projective plane those same incidence identities hold without field coordinates.

## No-repeat comparison: oval versus hyperoval

In PG(2,q), for k=q−1, the unrestricted multiplicity answer is q²−1. If every line may be used at most once, the exact answer is instead **q² when q is odd**, and **q²−1 when q is even**.

The omitted dual points must have at most two on any line. A set of such points has size at most q+2: from one of its points there are q+1 different lines to the others. At size q+2 this uses every line through every set point, so there are no tangents. From an external point, all lines then meet the set in zero or two points, impossible when its size is odd. Hence odd q permits at most q+1 omitted points. Over the field, (1,t,t²) for t∈F_q together with (0,0,1) give q+1 points with no three collinear. In characteristic two add (0,1,0): on a line through this extra point the finite parameter equation has no linear term, and squaring is bijective. Lines through both extra and infinity meet no finite parabola point. These constructions and point-line duality attain the stated distinct-test bounds. For an abstract projective plane, attaining q²−1 with distinct lines is exactly the existence of a hyperoval. In particular at q=3, k=2, allowing repeat types changes the optimum from nine to eight.

The [Fano line-test atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f114a81807497a9181e137bd7c55fbd489b39f16/concepts/exact-vs-noisy-traces/marked-binary-multicover-and-fano.md) supplied the incidence comparison; the [prefix-multicover card](https://github.com/eliottcassidy2000/abstract-structures/blob/ac4b87047aaddc222b3e23cbda0a70eddca05b6f/abstract-concepts/marked-chart-clean-latency-multicover-frontier.md) explains why starting with a pencil is a separate property; and the [heterogeneous budget card](https://github.com/eliottcassidy2000/abstract-structures/blob/5cea313088dbfa5e7bb8115d82606334773c6a86/abstract-concepts/marked-chart-multicover-heterogeneous-adaptive-noise.md) highlights what the uniform-demand complement does not solve.

## Exact small checks

```js
function budget(q,d,k) {
 const v=[1];for(let j=1;j<d;j++)v.push(q*v.at(-1)+1);
 let x=k,s=0;for(let j=d-1;j>=0;j--){let a=Math.floor(x/v[j]); x-=a*v[j];s+=a;}
 return q*k+s;
}
for(let q=2;q<=9;q++)for(let d=1;d<=5;d++)for(let k=1;k<=1000;k++){
 const D=budget(q,d,k)-k;
 const F=x=>Array.from({length:d},(_,i)=>Math.floor(x/q**(i+1))).reduce((a,b)=>a+b);
 if(F(D-1)>=k||F(D)<k)throw Error([q,d,k]);
}
for (const q of [2,3]){
 const V=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);
 for(let b=0;b<q;b++)V.push([0,1,b]);V.push([0,0,1]);
 const lines=V.map(a=>V.reduce((m,b,i)=>m|((a.reduce((s,x,j)=>s+x*b[j],0)%q===0)?1<<i:0),0));
 const pop=m=>{let s=0;while(m){s++;m&=m-1;}return s;};
 let max=0;for(let m=0;m<(1<<V.length);m++)if(lines.every(l=>pop(l&m)<=2))max=Math.max(max,pop(m));
 if(max!==(q===2?4:4)||V.length-max!==(q===2?3:9))throw Error("arc check");
}
```
