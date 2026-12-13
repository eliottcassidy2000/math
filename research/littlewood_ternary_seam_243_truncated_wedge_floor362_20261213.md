# The 243-row ternary seam needs at least 362 zero pairs

The unrestricted lower floor on 243 ternary addresses rises from [357 by wedge incidence](https://github.com/eliottcassidy2000/math/blob/6bb3b3c8a3570715d78b8459cbe71efa49c035f1/research/littlewood_ternary_seam_243_wedge_floor357_20261213.md) to **362**. The improvement limits concentration: one affine four-flat cannot supply more than the global number of distinct wedges. In higher ranks this gives zero fraction at least **362/29,403**. The result is a lower bound, not an attainment claim.

## A stronger degree envelope on each 81-row board

Use the [tensor-cap bound on maximum independent sets](https://github.com/eliottcassidy2000/math/blob/9e12d8fa37c2015d132fb901bcc0171dfd7a0e5a/research/littlewood_ternary_seam_projective_cap_floor39_20261213.md). If an 81-row zero graph has m edges, add the isolated infinity vertex. For independent set maximum α, set τ=82−α, and let d₀=54−α+[α≡1 mod3]. The span of selected difference tensors has dimension at most floor(d₀/2) and is projectively a cap with at least 2τ−m points. For vector dimensions 0,…,5 the upper bounds are 0,1,2,4,10,30, as in the linked proof. For higher dimensions omit this test. Together with τ≤m and α≤55, this yields a computable lower bound on τ by scanning α downward.

For any graph with m edges and minimum vertex cover τ, put D=m−τ. Drop isolated vertices and let x_i=degree_i−1, sorted in nonincreasing order. For the top k vertices, a cover formed from those vertices plus one endpoint per uncovered edge has size at most k+m−Σ_(i≤k)degree_i+binom(k,2). Hence
```
Σ_(i≤k) x_i ≤ D+binom(k,2).
```
Also Σ x_i≤3D. To see this, on the v nonisolated vertices choose a random ordering and take each vertex appearing before all of its neighbors. This gives an independent set of expected size Σ 1/(degree_i+1)≥(2v−m)/3, using 1/(d+1)≥(4−d)/6 for integers d≥1. Thus τ≤(v+m)/3 and 2m−v≤3D. A finite sorted-prefix dynamic program maximizes Σ binom(x_i+1,2) under just these inequalities, providing an upper bound on wedges. If D is unavailable beyond the checked range, simply omit this program's bound.

## Truncate before summing local capacities

Suppose a 243-row board has M zero edges. The 363 affine four-flats have excesses e_F=M_F−39 with sum E=40M−39·363, and each global wedge lies in at least 13 such flats. Let W be the global wedge count, and W₀=4M−729≤W by summing binom(deg,2)≥2deg−3. Any one four-flat contains at most W wedges, even if its degree envelope U(e_F) is larger. Consequently
```
13 ≤ Σ_F W_F/W ≤ Σ_F min(1,U(e_F)/W₀).
```
For each fixed M, set V(e)=min(W₀,U(e)), with V(0)=0 since a 39-edge local graph is a matching. Maximize Σ V(e_F) over nonnegative integer excesses of total at most E, using an unbounded knapsack as a conservative relaxation (the actual number of flats is finite). This upper bound is strictly less than 13W₀ at M=354,…,361. Smaller totals violate the ordinary first-moment averaging. The precise global maxima from the relaxation are 13,1292,2487,3692,4914,6167,7370,8577. At M=361 the required total is 9295. The relaxation alone does not reject M=362.

## Exact replay

```js
const C2=k=>k*(k-1)/2;
const cap=[0,1,2,4,10,30];
function cover(m){
 for(let a=55;a>=1;a--){
   const t=82-a,d=54-a+(a%3===1?1:0), w=Math.floor(d/2);
   if(t<=m&&(w>=cap.length||2*t-m<=cap[w]))return t;
 }
 throw Error("cover "+m);
}
function degree(D){
 let best=0,states=new Map([[0*(D+1)+D,0]]);
 for(let k=1;k<=3*D;k++){
   const n=new Map(), cap=Math.min(3*D,D+C2(k));
   for(const [key,old] of states){
     const s=Math.floor(key/(D+1)), p=key%(D+1);
     for(let x=1;x<=Math.min(p,cap-s);x++){
       const j=(s+x)*(D+1)+x,v=old+C2(x+1);
       if(v>(n.get(j)??-1))n.set(j,v);
       best=Math.max(best,v);
     }
   }
   states=n;
 }
 return best;
}
const L=Array.from({length:66},(_,d)=>degree(d));
const expected=[13,1292,2487,3692,4914,6167,7370,8577,9832];
for(let M=354;M<=362;M++){
 const E=40*M-39*363,W=4*M-729,V=[0];
 for(let e=1;e<=E;e++){
   const m=39+e,t=cover(m);
   V[e]=Math.min(W,L[m-t]??Infinity,C2(m));
 }
 const F=Array(E+1).fill(0);
 for(let x=1;x<=E;x++)for(let e=1;e<=x;e++)F[x]=Math.max(F[x],F[x-e]+V[e]);
 if(F[E]!==expected[M-354]||(M<362&&F[E]>=13*W))throw Error([M,F[E],13*W]);
 console.log({M,E,capacity:F[E],needed:13*W});
}
```
