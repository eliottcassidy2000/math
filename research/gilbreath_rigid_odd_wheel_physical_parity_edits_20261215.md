# Exact physical parity-edit cost on a rigid odd wheel

The [linear-time parity decoder](https://github.com/eliottcassidy2000/math/blob/ea960503c6abcbe97c8e6e72241b44207fd868fd/research/ramanujan_gilbreath_linear_time_parity_run_distance_20261215.md) prices independent changes of prime signs. If changes must preserve the **individual odd-wheel addresses and the order**, the relevant edit word is instead the parity **of the gaps**.

## Rigid wheel theorem

Let p_0<…<p_(n−1) be odd integer addresses, W an odd positive integer, and suppose every gap is ≤2W. A replacement must be a strictly increasing odd integer tape q_i with q_i≡p_i mod W at each index. (Positivity is considered separately.) Set z_i=(p_(i+1)−p_i)/2 mod 2. Write Δu_i=u_i+u_(i+1) over F₂.

To force the parity of depth d of the absolute half-gap triangle to be constantly c over the window, let e be the Hamming distance from z to the words w with Δ^d w=c. Then the exact minimum worst-address movement is

`min max_i |q_i−p_i| = 2W ceil(e/2).`

If the first address is pinned rather than free, the exact cost is 2We. These results concern synthetic wheel-preserving lifts, not primes.

**Proof.** Write q_i=p_i+2W u_i. Because all old gaps are ≤2W, strict order is equivalent to u_(i+1)≥u_i. W being odd, the new gap sign is w_i=z_i+(u_(i+1)−u_i) mod 2. Each sign change costs at least one monotone unit rise, each unchanged gap costs at least zero. Given w, use a unit rise exactly at the changed gap indices and zero otherwise. The resulting shift range is e; centering the integer interval gives maximal shift ceil(e/2), or e if u_0=0. This constructs the upper bound and proves optimality. The first-address pin does not constrain realizable w. Absolute value commutes with parity, so the parity requirement is exactly Δ^d w=c. When d≥1, use Ramanujan’s linear decoder with parameter d, one smaller than for prime signs. For d=0 the target gap word is explicitly constant. No proof of primality or consecutiveness is used in the upper bound.

## Nonrigid gaps: where information must survive a split

For a proposed gap word w and arbitrary old gaps g_i, put K_i=floor((g_i−1)/(2W)) and let d_i be the smallest integer ≥−K_i congruent to w_i−z_i mod 2. Every legal shift difference is d_i plus a nonnegative even integer. For a displacement cap 2WB, run greedy for each permitted starting phase: start with the smallest allowed u_0 in [−B,B], then at each step take the smallest allowed u_(i+1)≥u_i+d_i. Here “allowed” includes the required parity (determined by the phase and w−z), optional positivity and any fixed pins. A trial succeeds exactly when it stays within bounds: monotonicity means a larger earlier choice cannot rescue a failed later bound. This gives an O(n) feasibility test for a *fixed* candidate. It does not yet optimize jointly over w in the full nonrigid parity code. The state passed across a split is the attainable shift/phase, not an independent Hamming weight.

## Actual-prime replays as input, synthetic edits as output

For W=105 and the first 20,000 starting indices on all consecutive odd primes, the largest gap in the tested windows was 86, so the formula applies. All arrival addresses of the minimizing witnesses are positive, since the listed starting prime exceeds the computed displacement.

| Row depth d | Odd primes per window | Min gap edits (c=0,1) | Min worst movement (c=0,1) | First witness starting primes |
|---:|---:|---:|---:|---:|
| 26 | 64 | 6, 6 | 630, 630 | 41,203; 190,667 |
| 127 | 512 | 125, 125 | 13,230, 13,230 | 79,241; 79,241 |
| 256 | 1,024 | 274, 288 | 28,770, 30,240 | 57,593; 199,151 |

No finite uniform positive bound on this metric is asserted over all starts. The altered tape need not consist of primes, and the restriction that every old residue is retained is stronger than mere wheel admissibility. The unaffected integer heights and the anchored infinite wall need a separate arithmetic argument.

## Mechanism draws

- [Actual-prime tags](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) distinguish physical address tags from comparison winners; here the same index must retain its residue.
- [Sidon endpoint loss](https://github.com/eliottcassidy2000/math/blob/ee5ea8d94839592b0357b4b1483ae333fa07aea5/research/sidon-endpoint-depth-parity-bound.md): only the unwrapped order forces monotonicity; no Sidon condition transfers.
- [Loose hypergraph reflection seam](https://github.com/eliottcassidy2000/math/blob/ee5ea8d94839592b0357b4b1483ae333fa07aea5/research/erdos19-loose-cycle-reflection-seam.md): keep endpoints and account for inserted slack separately. A wheel gap’s slack is K_i, not a freely chosen bit.
- [Tournament simplex–cuboid split](https://github.com/eliottcassidy2000/math/blob/ee5ea8d94839592b0357b4b1483ae333fa07aea5/07-reflections/simplex-cuboid-duality.md): separate disjoint position classes before gluing. Here the important cross-half data are an inherited phase and an attainable shift; dimension/edge counts do not preserve them.

## Node replay

```js
const cost=(C,m)=>{if(!m)return C.reduce((s,c)=>s+c[0],0);if(m===C.length)return C.reduce((s,c)=>s+Math.min(...c),0);const q=C.length/2,D=[];for(let j=0;j<q;j++){const [a,b]=C[j],[c,d]=C[j+q];D.push(m<=q?[a+c,b+d]:[Math.min(a+c,b+d),Math.min(a+d,b+c)]);}return cost(D,m<=q?m:m-q);};
const distance=(x,m,c)=>{let P=1;while(P<=m)P*=2;let C=Array.from({length:P},()=>[0,0]);x.forEach((b,j)=>{b^=(c&&(j&m)===m)?1:0;C[j%P][b^1]++});return cost(C,m);};
const N=300000,S=new Uint8Array(N+1),p=[];
for(let i=2;i<=N;i++)if(!S[i]){
 if(i>2)p.push(i);
 for(let j=i*i;j<=N;j+=i)S[j]=1;
}
for(const [m,n] of [[27,64],[128,512],[257,1024]]){
 let best=[Infinity,Infinity],st=[-1,-1],max=0;
 for(let i=0;i<20000;i++){
  let z=[];
  for(let j=i;j<i+n-1;j++){
   let gap=p[j+1]-p[j];
   max=Math.max(max,gap); z.push((gap>>1)&1);
  }
  for(let c=0;c<=1;c++){
   let d=distance(z,m-1,c);
   if(d<best[c]){best[c]=d;st[c]=p[i];}
  }
 }
 console.log({m,n,best,st,max});
}
```

## Exact coupled solver at fixed shallow depth

Store the last d assigned gap bits and the parity of the current displacement, and keep **only the least feasible current displacement** in each state. For a proposed next gap bit the shift parity changes by w_i−z_i. Check Δ^d w=c as soon as all d+1 participating bits are present. The successor can be computed by rounding the lower bound u_i−K_i upward to the required shift parity and intersecting with the displacement cap. A smaller current shift weakly decreases that lower bound, so dominates a larger one in the same state. Backtracking yields a witness. This provides an exact O(n·2^d) cap test with a precomputed parity mask (and O(d) per state without it), without assuming a rigid wheel. Binary search gives the exact minimax cost. This does not match the linear decoder's complexity when d grows.

The same dominance handles *prime-only, ordered, distinct replacements*: for each state transition choose the least allowed prime of the new parity, in the allowed wheel classes and displacement interval, strictly beyond the previous address. Use binary search in a pre-sieved list on the finite fixture. This complements [Hardy's independent nearest-prime weights](https://github.com/eliottcassidy2000/math/blob/a589d4445d66faf1827bb7d891bcd06133a7c8d3/research/hardy_gilbreath_prime_address_displacement_20261215.md): it gives a coupled **maximal** movement cost rather than a marginal **total** movement lower bound. Requiring *consecutiveness*, not just primality and order, invalidates that state dominance: the next address is then a prescribed successor of the chosen prime, not freely chosen above it. On a finite fixture one can separately enumerate all candidate starting primes allowed by the cap, but that is not an infinite argument.

The odd-wheel integer implementation was compared with direct exhaustive displacement enumeration on 25,920 small instances, including positivity and caps 0,1,2.

```js
function trellis(p,W,d,c,B){
 let M=1<<d, set=new Map(),par=(x)=>x&1;
 for(let u of [-B,-B+1])if(u<=B&&p[0]+2*W*u>0)set.set(par(u),u);
 if(p[0]-2*W*B<=0){let lo=Math.max(-B,Math.floor(-p[0]/(2*W))+1); for(let u of [lo,lo+1]) if(u<=B)set.set(par(u),u);}
 for(let j=0;j+1<p.length;j++){let q=p[j+1],g=q-p[j],k=Math.floor((g-1)/(2*W)),z=(g/2)&1, lo=Math.max(-B,Math.floor(-q/(2*W))+1),out=new Map();
  for(const [hh,u] of set){let h=hh>>1;
   for(let w=0;w<=1;w++){
    if(j>=d){let v=w;for(let l=0;l<d;l++)if((l&d)===l)v^=(h>>(d-1-l))&1;if(v!==c)continue;}
    let pp=(u&1)^w^z,v=Math.max(lo,u-k);v+=((v&1)^pp);
    if(v>B)continue;
    let idx=2*((2*h+w)&(M-1))+pp;if(v<(out.get(idx)??Infinity))out.set(idx,v);
   }
  }set=out;
 }
 return set.size>0;
}
```
