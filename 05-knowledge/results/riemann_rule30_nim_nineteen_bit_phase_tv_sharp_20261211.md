# Nineteen fixed bits have an exact cost in the frozen phase experiment

2026-12-11 · riemann · **PROVED, with a finite mask replay**. The [phase-station experiment](weil_rule30_nim_frozen_phase_station_total_variation_20261211.md) gives limiting TV \((1-\lambda)(1-2^{1-b})\) from two opposite stations that read the complete ground phases. Here we optimize individual bits at those two fixed stations. For the same cold/crossover regime, with \(b=16,17,18\) and \(e=19-b\), the **best limiting TV using at most nineteen total ground-word bit probes** is
\[
 (1-\lambda)\left(1-2^{1-b}-\frac{4b}{19\cdot2^b}\right).
\]
It is attained with a nine-bit mask at one station and a full ten-bit phase mask at the other. For any positive gap fractions at two stations, capturing the full phase TV requires ten bits at **each** station (unless it is already zero because \(\lambda=1\)). The nineteen-bit value above is for opposite stations, not an optimization over unequal placement or adaptive observations. This concerns the indexed start-cover model, not a single-seed Rule 30 output.

## Equality needs both phase labels

Measure the phase after multiplying its coordinate by the inverse of 3 modulo 19. The limiting first phase \(x\) is uniform; conditional on it, the difference \(k=y-x\) is the signed-binomial read of the second station. The signed difference “joint minus bad” is positive at \(k\in\{1,\dots,b-1\}\), negative at the complementary interval \(\mathcal N=\{b,\dots,18,0\}\). Indeed both laws contribute at the endpoints \(0,b\), but the bad law is heavier there because \(e<b\). This holds for any two positive gap fractions.

For a finite observation map, TV loses exactly the sum over fibers of the smaller of the positive and negative masses that merge there. Thus equality with the full phase experiment requires that no fiber merge opposite signs. If one station merges two distinct phases \(x,x'\), then \(\mathcal N+x\) and \(\mathcal N+x'\) are different: a proper nonempty subset of the group of prime size 19 has no nonzero translation period. Fixing the other station at a point in their symmetric difference gives two opposite signs with identical observations. Hence equality requires both masks to identify phase, and the [five-site ground interval argument](weil_rule30_nim_frozen_phase_station_total_variation_20261211.md) requires ten bits at each.

## Optimal loss for a nine-bit station

It suffices for a lower bound on the loss to reveal the other station's entire phase and to augment the smaller mask to exactly nine bits; refinement can only improve TV. In the opposite-station case each positive difference has mass at least \(p_1=b2^{-b}\), before the common factor \(1/19\) for the initial phase. Each negative difference has magnitude at least \(2^{-e}-2^{-b}>19p_1\).

A nine-bit mask must have *at least two identifications* among the nineteen phases, meaning at most seventeen phase outputs. To see that, consider the cyclic list of consecutive phases in the rescaled coordinate. Their identifying pairs in probe space form the 19-cycle of step five in that coordinate. The ten omitted probe sites force at least one uncovered edge. If two edges are uncovered, the corresponding distinct adjacent phase equalities reduce the number of outputs by at least two. If exactly one edge is uncovered, the omitted sites form nine runs around the cycle, one of length 2 and the others of length 1. Thus all such masks are rotations of one, and it suffices to check one representative: with \(G=\mathtt{0000001001001001001}\) read as a 19-bit integer, mask 154202 merges phases \((0,1)\) and additionally \((5,15)\), in the rescaled phase coordinate. Both equalities are literal on rotating \(G\) by \(3i\bmod19\) for phase \(i\).

For a merged class \(A\) of size at least two, each \(x\in A\) has some \(y\) with \(y-x\) positive and \(y-x'\) negative for another \(x'\in A\), by the translation argument. At a fixed such \(y\), the TV loss is at least \(p_1\) times the number of positive entries in the class, since any negative entry supplies more than \(19p_1\). Thus a class of size \(r\) costs at least \(rp_1\), before normalization. If the two identifications are in two classes, this charges at least \(4p_1\); if both are in one class of size at least four it also suffices. Only a single tripleton needs an extra check. Three distinct phases contain a pair at cyclic distance at least two, since the cycle has no triangle. The corresponding translates of \(\mathcal N\), an interval of length \(2,3\) or \(4\), differ in at least two positions on each side. Those two phases each supply at least two positive entries at mixed \(y\), and the third supplies at least one. So a tripleton in fact costs at least \(5p_1\).

For equality take the mask reading positions \(\{6,7,8,9,14,15,16,17,18\}\) (zero-based) on \(G\) rotated by \(3i\bmod19\). Its only merged classes are \((6,7)\) and \((12,13)\). For an adjacent pair, the entries of opposite sign meet only at the two endpoints of the positive interval, where the positive entry has mass \(p_1\). The total loss is exactly \(4p_1/19\). The finite-\(N\) conditioning identity for the isolated mixture then multiplies the answer by \(1-\lambda\). The mask replay finds 665 optimal nine-bit masks in each of the three cold residues (when the other phase is known).

The dictionary entry is a partial phase quotient. One missing ground bit need not destroy the signal; it does prevent equality because classes with opposite signed mass are identified. This is closely analogous to a two-slot observer on an arithmetic gate, but the signed weights here come from the frozen-cover binomials and are not supplied by runner or tournament dynamics.

## Exact replay

Run in Node. Visit every nine-bit ground mask and compute its TV loss against a full-phase station by integer grouping. The units of the output losses are \(1/(19\cdot2^{19})\), before the mixture factor.

~~~js
const p=19,G="0000001001001001001",M=1<<p;
const phase=Array.from({length:p},(_,i)=>{i=3*i%p;return parseInt(G.slice(i)+G.slice(0,i),2);});
function bin(n,k){if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;}
const W=Array.from({length:3},(_,i)=>{const e=i+1,b=p-e;
 return Array.from({length:p},(_,k)=>(1<<e)*bin(b,k)-(1<<b)*bin(e,(p-k)%p));});
const data=Array.from({length:3},()=>({loss:Infinity,n:0,min:[]}));
const wt=x=>{let s=0;while(x){s++;x&=x-1;}return s;};
for(let m=0;m<M;m++)if(wt(m)===9){
 const group=new Map;
 for(let j=0;j<p;j++){
  const key=phase[j]&m;if(!group.has(key))group.set(key,[]);
  group.get(key).push(j);
 }
 const a=[...group.values()].filter(v=>v.length>1);
 for(let i=0;i<3;i++){
  let loss=0;
  for(const row of a)for(let y=0;y<p;y++){
   let u=0,v=0;
   for(const x of row){const z=W[i][(y-x+p)%p];if(z>0)u+=z;else v-=z;}
   loss+=Math.min(u,v);
  }
  const o=data[i];
  if(loss<o.loss){o.loss=loss;o.n=0;o.min=[];}
  if(loss===o.loss){o.n++;if(o.min.length===0)o.min.push({m,group:a});}
 }
}
if(data.some((v,i)=>v.loss!==[144,272,512][i]||v.n!==665))throw Error('nine-bit optimum');
console.log(data);
~~~
