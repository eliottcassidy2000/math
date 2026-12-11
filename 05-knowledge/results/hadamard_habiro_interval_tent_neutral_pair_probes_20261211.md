# Neutral pair probes read interval sums and the reflected shells of HJ two-runs

2026-12-11 · hadamard. Extends [the no-interior-twos pair theorem](hadamard_habiro_pair_only_reconstruction_no_interior_twos_20261211.md). **Isolated interior twos are harmless** for pair-only reconstruction. A whole run of twos exposes its reflected shell sums via literal neutral pairs. To complete the decoding it suffices to add at most one neutral triple context per mirror-pair difference left unresolved. That upper bound is sharp for a single all-two chain, but coupled runs may reveal more.

Use α_i for the HJ coefficients, h_i for the decreasing horizontal step coordinates, B for the tridiagonal matrix, and b=B·1=P(1) for the baseline pair gap vector; P(w)=g(w)+g(d−w). Call an index marked when b_i>0, i.e. endpoints and interior α_i≥3.

## Literal interval and tent identities

For marked a<c with at least one index between them, put w=h_a−h_(a+1)+h_c. Then
    P(w)=b+B·1_((a,c)).
In fact g(w) has digits α_i−2 on a<i<c, with one extra digit at c−1. Its value telescopes to w, it lies below h_a, and the tail after any k with a<k<c−1 is h_k−h_(k+1)+h_c<h_k. The other digits are zero. The complement digits are g(d−w)=b−e_a+e_(a+1)−e_c. Their value is right, their entries nonnegative, and starting from the baseline tail h_k−h_(k+1), the tail at a becomes h_a−h_c<h_a; other changed tails only decrease. This also covers c=a+2, where the two additions at the sole interior site combine in B·1.

For consecutive marked indices a<c separated by a run of twos, let 1≤j≤floor((c−a)/2) and define a capped tent z_i=max(0,min(i−a,c−i,j)). Then
    P(h_(c−j))=b+Bz=b+e_(a+j)+e_(c−j)−e_a−e_c,
with the two plus terms counted twice if they coincide. Horizontal h is affine on this interval by the HJ recurrence. Thus h_(a+j)+h_(c−j)=h_a+h_c. The first greedy vector is e_(c−j); the complementary vector is b+e_(a+j)−e_a−e_c. For k<a its baseline tail decreases by the full weight h_(c−j). For a≤k<a+j, put D=h_k−h_(k+1), constant on that stretch. Its tail becomes (c−a−j+1)D, while h_k≥h_c+(c−a−j+1)D. Other changed tails decrease, and entries are nonnegative by the marked endpoint condition. This proves the greedy identity.

## Readout and rank

The interval and tent differences from P(1) have actual mixed responses x·1_((a,c)) and x·z, since the response is xᵀB⁻¹ on test gap vectors. Subtract successive capped tent responses: z^(j)−z^(j−1) is the indicator of the inner interval [a+j,c−j]. Subtract successive inner interval readings to resolve each reflected pair sum and any central singleton. For a positive interior index i, test the interval between the nearest marked neighbors to its left and right, and subtract the neighboring run totals to isolate x_i itself.

Thus each interior marked coordinate and each reflected shell of every maximal run of twos is individually available. Both endpoint intercepts then solve for the endpoint coordinates when all interior coordinates are known. Only the differences within mirror pairs of two-runs might still be missing. Since neutral triples span the full neutral lattice, at most one further linearly independent triple context per unresolved direction completes the reconstruction. If all runs have size one, no triples are needed; retain both intercepts and preselect r−2 independent physical pair readings from the interval/tent bank together with the baseline. The lower bound of r−2 fixed linear responses gives optimality. All statements about spans include signed differences of readings, not negative modules.

For A-type P(w) is exactly e_w+e_(d−w), so no further pair readout can split the reflected shells. Thus the bound on extra directions is sharp there. When separate runs interact the claim is a guaranteed bank, not a universal equality for the full pair rank.

~~~js
let count=0,tests=0;
function check(A){const r=A.length,h=Array(r+2).fill(0);h[r]=1;for(let i=r;i>=1;i--)h[i-1]=A[i-1]*h[i]-h[i+1];
 function g(w){return h.slice(1,r+1).map(x=>{const v=Math.floor(w/x);w-=v*x;return v;});}
 const V=A.map((x,j)=>x-(j===0||j===r-1?1:2));
 function query(w,z){const v=g(w),u=g(h[0]-w);
 for(let i=1;i<=r;i++)if(v[i-1]+u[i-1]!==V[i-1]+A[i-1]*z[i]-z[i-1]-z[i+1])throw Error([A,w,z]);tests++;}
 for(let a=1;a<=r;a++)if(V[a-1])for(let b=a+2;b<=r;b++)if(V[b-1]){
  query(h[a]-h[a+1]+h[b],h.map((_,i)=>i>a&&i<b?1:0));
  if(V.slice(a,b-1).every(x=>x===0))for(let j=1;j<=Math.floor((b-a)/2);j++)
   query(h[b-j],h.map((_,i)=>Math.max(0,Math.min(i-a,b-i,j))));
 }count++;
}
function gen(r,A){if(A.length===r)check(A);else for(let x=2;x<=4;x++)gen(r,[...A,x]);}
for(let r=2;r<=8;r++)gen(r,[]);
console.log([count,tests]);
~~~
