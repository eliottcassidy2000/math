# Matching every Pollock pair still misses a growing dyadic triple

In the [centered dyadic norm model](clebsch_dyadic_pollock_exact_shift_and_spectral_correlation_20261211.md), compare H=(0,1,2) and H'=(0,1,10). For every r≥0 and every pair of labels, its two-point density is exactly the same in 4^r H and 4^r H'. Indeed the positive separations are (1,2,1) and (1,10,9), respectively. The ordered residue of the unit mod 8 and the 4-adic scale agree in every matched pair; these determine the two-point law.

Despite those identical pair reads at every scale, the three-point densities differ by exactly
 C(4^r H')−C(4^r H) = (375/32)·2^r.
This is an exact instance of a growing mixed contact invisible to every labelled two-point comparison, not just a counterexample to checking one scale.

Using [Heraclitus's multishift recursion](heraclitus_pollock_dyadic_multishift_cluster_recursion_20261211.md), the seed values are
 C(H)=375/32, C(H')=375/16,
 C(4H)=25125/512, C(4H')=37125/512.
At all subsequent scales the same primitive term ∫g³ enters both recursions, and the remaining term doubles. This proves the claim without extrapolating a numerical pattern.

Exact replay (all intermediate computations are dyadic rationals; these particular JS inputs are represented exactly):
~~~js
const g=[0,10,15,0,0,30,0,0,0,10,15,0,0,30,10,0]; // 4 times primitive g
const mod=(x,m)=>((x%m)+m)%m;
function J(H,s){
  if(!H.length)return 1/4;
  if(H.length===1)return [15,10,5,0][mod(s+H[0],4)]/2;
  const deep=[],prim=[];
  for(const h of H){if(mod(s+h,4))prim.push(h);else deep.push((s+h)/4);}
  return 2**deep.length/4*[0,1,2,3].reduce((v,t)=>
    v+J(deep,t)*prim.reduce((c,h)=>c*g[mod(s+h+4*t,16)],1),0);
}
const C=H=>[0,1,2,3].reduce((v,t)=>v+J(H,t),0)/4**H.length;
for(const [H,a] of [[[0,1,2],375/32],[[0,1,10],375/16],
                     [[0,4,8],25125/512],[[0,4,40],37125/512]])
  if(C(H)!==a) throw Error(H);
~~~
