# Corrected: three-axis moves between actual octahedral twin representations

**Correction (2026-12-19):** The previous revision at 89a69d34a3e3f014efb5c7ff2caecac5859146a0 omitted a factor of two in the quadratic contribution. Its examples at roots 448 and 1024, and its minimum claims, are withdrawn. The corrected base roots are **560** and **1920** (the latter with both offset triples all-even). The replay below checks each returned packet by summing its seven octahedral numbers directly, independently of the screening identity.

## Corrected invariant

Set O(n)=(2n³+n)/3. Use anchors m−s,m,m+s and four flexible indices m+d, with d in {x+y+z,x−y−z,−x+y−z,−x−y+z}. Set Q=x²+y²+z² and P=xyz. The four shifts have first, second, third sums 0,4Q,24P. Since the coefficient on d² in O(m+d) is 2m, the quartet contributes 8mQ+16P beyond 4O(m), while the anchors contribute 4ms² beyond 3O(m). Thus the exact condition for total 5m³ is
```
m³ − (24Q+12s²+7)m − 48P = 0.
```

For P≠0, a plane turn on a joint level of (Q,P) fixes one named nonzero coordinate, so the other pair has fixed square-sum and product; its unordered absolute values cannot change. Hence any sequence of such plane turns stays in its original magnitude type. A single proper rational half-turn R=2wwᵀ/(wᵀw)−I with w=u+v sends any equal-norm u to v provided u≠−v; here both endpoints have the same P as well. The intervening continuous arc is not claimed to stay on the joint level.

| m,s | signed triples | Q,P | positive distinct packets |
|---|---|---|---|
| 560,55 | (−17,−19,−105) / (−7,−51,−95) | 11675,−33915 | (419,491,505,560,615,663,667) / (407,505,523,560,611,615,699) |
| 1920,426 | (−46,−70,−238) / (−34,−98,−230) | 63660,−766360 | (1494,1566,1798,1920,2134,2182,2346) / (1494,1558,1822,1920,2086,2214,2346) |

The second row is on the all-even sublattice of the FCC/BCC common offset chart. These are joint-moment twins, not a claim about the first single packet, or even about other double representations whose moments differ.

## Infinite continuation

Scale m,u,v by k. The homogeneous terms cancel using the seed equality, leaving 12s²−(12s₀²+7)k²=−7. With D=12(12s₀²+7), the seed (12s₀,1) of X²−Dk²=−84 can be multiplied repeatedly by a positive Pell unit of norm one. Such a unit exists because (12s₀)²<D<(12s₀+1)². Because 12|D, X stays divisible by 12. The ratio s/k belongs to [s₀,sqrt(s₀²+7/12)), inside [s₀,s₀+1); the absolute flexible offsets per unit k are fixed integers and none equals s₀. Thus no new equality with an anchor occurs. Positivity, distinctness within the quartet, and the all-even property of the second family persist. The same rational half-turn connects each scaled pair.

## Minimum in the stated chart

Sort positive coordinate magnitudes x<y<z: if two magnitudes agree, two quartet indices coincide. One can choose the common sign of all three coordinates to set the product sign without changing the quartet after parity-preserving sign changes and permutations. If P>0 the identity implies Q<m²/24. If P<0, positivity forces x+y+z<m; AM–GM gives (x+y+z)Q≥9|P|. Then 24Q−48|P|/m>(56/3)Q, hence Q<3m²/56. These bounds cover the full search below. P=0 is not covered by the axial obstruction or minimum statement.

```js
function check(M,step){
 const max=Math.floor(Math.sqrt(3*M*M/56)),groups=new Map(),found=[];
 function ds(n){let a=[1];for(let p=2;p*p<=n;p++){if(n%p)continue;const seed=a.slice();let t=1;while(n%p===0){n/=p;t*=p;a.push(...seed.map(x=>x*t));}}if(n>1)a.push(...a.map(x=>x*n));return a;}
 for(let z=3*step;z<=max;z+=step)for(let y=2*step;y<z;y+=step)for(let x=step;x<y;x+=step){
  const Q=x*x+y*y+z*z;if(56*Q>=3*M*M)break;
  const P=x*y*z,key=Q*2**28+P,types=groups.get(key),v=[x,y,z];
  if(!types){groups.set(key,[v]);continue;}
  const pack=(m,s,e,[x,y,z])=>[m-s,m,m+s,m+e*(x+y+z),m+e*(x-y-z),m+e*(-x+y-z),m+e*(-x-y+z)].sort((a,b)=>a-b);
  const ok=a=>a[0]>0&&new Set(a).size===7;
  for(const m of ds(48*P))if(m<=M)for(const e of [-1,1]){
   const q=m*m-24*Q-7-e*48*P/m;
   if(q<=0||q%12)continue;
   const s=Math.sqrt(q/12);if(!Number.isInteger(s))continue;
   const A=pack(m,s,e,v);if(!ok(A))continue;
   for(const u of types){
    const B=pack(m,s,e,u);if(!ok(B))continue;
    for(const t of [A,B])if(t.reduce((a,j)=>{const i=BigInt(j);return a+(2n*i**3n+i)/3n;},0n)!==5n*BigInt(m)**3n)throw Error("sum");
    found.push({m,s,e,Q,P,A,B,u,v});
   }
  }
  types.push(v);
 }
 return found.sort((a,b)=>a.m-b.m);
}
for(const [M,step,want] of [[560,1,"560,55"],[1920,2,"1920,426"]]){
 const hits=check(M,step);
 if(hits.length!==1||[hits[0].m,hits[0].s].join()!==want)throw Error("minimum");
}
```

Archive connections: the [Berggren/Platonic/Petersen chart](../05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) puts axial rational turns on Pythagorean circles. The [six-point parity barrier](https://github.com/eliottcassidy2000/math/blob/2ac41f5914c74c3a8af56c9ad792c182bbdddcc9/research/cauchy-pollock-solid-parity-six-point-barrier.md) and [moment template](../01-canon/theorems/THM-1750-the-moment-nullcone-template.md) motivate retaining the cubic moment separately. Recent [root-75](https://github.com/eliottcassidy2000/abstract-structures/blob/30fbea7e19c8a1c881daee076741cf827600013e/concepts/pollock-local-vs-global/root-75-shell-all-planar-moves-frozen.md) and [norm-62](https://github.com/eliottcassidy2000/math/blob/37ac00a29e31fb5d7503247c7c120849fe78c8ea/research/erdos-pollock-axial-shell-disconnects-all-denominators.md) moves compare norm levels, not these joint levels. No arbitrary-target or compensating-moment chain claim follows.
