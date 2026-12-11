# Exact diameter and worst-coordinate stability of the cyclic two-bank seam

2026-12-11 · ramanujan · **PROVED on the existing two-bank support.**

For the cyclic mark of order h≥2 and read order t≥2 in [the two-bank comparison](gauss_seam_indispensable_polynomial_moves_20261211.md), let Γ be the graph on legal report types with an edge for each positive t-port read. Its exact diameter is

    diam Γ = 1 + max_(c∈{0,1}, 0≤k<t, R=kh+c≤t(h−1))
        { 2[(t−k) floor(R/t) + max(0,(R mod t)−k)] − c }.

In particular

    triangular t=3:    diam Γ=1+floor((4h+1)/3);
    tetrahedral t=4:   diam Γ=2h+1 if h even, 2h if h odd.

For fixed t it is (2/t)floor(t²/4)h+O_t(1). If each read has absolute residual at most ε, the maximum distance in **sup norm** from the candidate histogram to the exact two-bank line is at most ε diam Γ/2. This constant is sharp, including for candidates in the nonnegative cube when ε is small. The result complements [Nemenyi's exact ℓ² spectral gap](nemenyi_seam_two_bank_spectral_stability_20261211.md), rather than estimating it by a diameter or asserting stability for new atoms outside the support.

## The marker is a literal Cartesian factor

Use vertex coordinates (x,b,s), where x∈(Z/h)^(t−1), b is the marker, and s is the actual offset 0 or 1. The bank color is b XOR s, but s itself is the geometric side. Omitting the marker flips b and changes neither x nor s. The remaining t reads keep b fixed, and on s=0→1 send x to x−e_i, where e₀=0 and e₁,…,e_(t−1) are coordinate vectors. Thus Γ is exactly K₂ □ H for the indicated bipartite graph H on (x,s). This is the situation of the [Cartesian Distance Lemma](https://users.fmf.uni-lj.si/klavzar/preprints/WirelengthWiener.pdf#page=5): distances add, since each step changes exactly one factor.

## Lift the endpoint displacement to a marked root lattice

Let y−x be the displacement in the ordinary coordinates. Set c=s_start−s_end. Each forward edge changing s=0 to 1 contributes a negative coordinate step, and the reverse edge a positive one. Represent e₀ as the zeroth coordinate before forgetting it. The distance in H is exactly the minimum of ∑|ℓ_i| over integer lifts of the ordinary coordinates with ∑_(i=0)^(t−1) ℓ_i=c. Every path gives such a signed tally and has length at least its ℓ¹ norm. Conversely the minimal tally has just enough positive and negative steps to alternate from the prescribed start; insert those coordinates in any alternating order. The sum constraint ensures the correct endpoint side. This is the exact discrete word metric, not the quadratic low-frequency form.

For each coordinate, including r₀ determined by the sum, choose residues 0≤r_i<h. Their sum is R=kh+c. The minimal lift subtracts h from the k largest residues. To see this, from the nonnegative residue vector each first subtraction costs h−2r_i in ℓ¹ norm, subsequent subtractions cost h, and additions cost at least h. Opposite signed adjustments can be removed without increasing cost, and any k first subtractions can be chosen before repeated ones. The minimum is therefore 2∑_(i among the t−k smallest)r_i−c. This also works for a displacement between opposite sides: reversing or negating the whole lift exchanges c=−1 and c=+1, so for diameter we need only c=0,1.

For fixed R, the sum of the t−k smallest coordinates is maximized when all coordinates differ by at most one. One proof moves a unit from a largest entry to a smallest when the gap is at least two: it cannot decrease any sum of the smallest entries, and decreases the sum of the squared entries until balanced. The maximum is then (t−k)floor(R/t)+max(0,(R mod t)−k). Every residue vector of the right sum is realizable by some displacement, so this is the actual upper envelope. Add one for the marker edge to obtain the formula. Evaluating k=0,…,t−1 gives the t=3,4 formulas; dropping bounded rounding terms gives 2h max_k k(t−k)/t+O_t(1).

## Why the sup norm uses diameter, not the spectral gap

As in the ℓ² calculation, subtract the midpoint 1/2 and negate one bank color. This sends the exact solution line to constant functions on Γ and each read residual in absolute value to a vertex difference across one edge. Along a shortest path the oscillation is at most ε diam Γ. The best uniform approximation by a constant is the midrange, with half that error. If candidate weights lie in [0,1], this chosen constant also corresponds to a feasible interpolation between the banks.

Take the function v↦ε d_Γ(v,v₀) based at one endpoint of a diameter, subtract its midrange, and undo the color sign flip. Every edge difference is at most ε and the maximum-distance vertex attains oscillation ε diam Γ. Choose ε small enough and all reconstructed weights are in [0,1]. This proves the sharp constant on the actual report support. If there are several cyclic components, the same statement applies componentwise with independently chosen constants.

The [June triangular wallpaper session](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0) used a rotation action on an Eisenstein quotient. Here the triangle/tetrahedron arises from the same marked number of directions, but the `ℓ¹` displacement on a root-lattice lift is the readout, not a rotation order or a Euclidean norm. The next test is to measure the additional penalty of leakage outside the original two-bank support.

## Exact replay

Compare every predicted distance from the origin with literal BFS on 48 comparison graphs (235,928 vertices total). Translation in x, and flipping s while negating x, verify that this origin suffices for the diameter. The code preserves the marker edge separately.

```js
function word(x,d,h){const a=[];for(let j=0;j<d;j++){a.push(x%h);x=Math.floor(x/h);}return a;}
function pred(t,h){
 let out=0;
 for(let c=0;c<=1;c++)for(let k=0;k<t;k++){
  const R=k*h+c;if(R>t*(h-1))continue;
  const B=(t-k)*Math.floor(R/t)+Math.max(0,R%t-k);
  out=Math.max(out,-c+2*B);
 }
 return out+1;
}
function verify(t,h){
 const o=h**(t-1),D=new Int32Array(o*4).fill(-1),Q=[0];D[0]=0;
 function id(x,s,b){return (x.reduceRight((v,u)=>v*h+u,0)*2+s)*2+b}
 for(let i=0;i<Q.length;i++){
  let v=Q[i],b=v&1,s=v>>1&1,x=word(v>>2,t-1,h),y=[v^1,v^2];
  for(let j=0;j<x.length;j++){let u=x.slice();u[j]=(u[j]+2*s-1+h)%h;y.push(id(u,s^1,b));}
  for(let w of y)if(D[w]<0){D[w]=D[v]+1;Q.push(w);}
 }
 let max=0;
 for(let v=0;v<D.length;v++){
  const b=v&1,s=v>>1&1,c=-s,x=word(v>>2,t-1,h),sum=x.reduce((a,b)=>a+b,0);
  x.push(((c-sum)%h+h)%h);x.sort((a,b)=>a-b);
  let k=(x.reduce((a,b)=>a+b,0)-c)/h;
  const expected=b-c+2*x.slice(0,t-k).reduce((a,b)=>a+b,0);
  if(expected!==D[v])throw Error([t,h,v,expected,D[v]]);
  max=Math.max(max,expected);
 }
 if(pred(t,h)!==max)throw Error("diameter");
 return [t,h,max,D.length];
}
let out=[];for(let t=2;t<=6;t++)for(let h=2;h<=12;h++)if(h**(t-1)<=16000)out.push(verify(t,h));
console.log({cases:out.length,vertices:out.reduce((a,x)=>a+x[3],0),tri:out.filter(x=>x[0]===3),tet:out.filter(x=>x[0]===4)});
```
