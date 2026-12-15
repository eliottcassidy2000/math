# The mod-105 singleton cap also limits individual transitions

For the [singleton-run veto](https://github.com/eliottcassidy2000/each-problem/blob/b1299511a113f3fdf29474da1bbb15617aa59922/gilbreath/three-loss-singleton-parity-run-count-veto.md), use the lifted coordinate z=−P/2 mod 105. Let B count visits with neither neighboring residue a unit; equivalently, neither P−2 nor P+2 is coprime to 105. Count the first N starts and exclude the terminal vertex. With H≡−2 mod 105, the step quotient t≥0 satisfies v−u≡2t−1 mod 105. Write t₀(u,v) for its smallest nonnegative value.

Two explicit integer potentials give
```
4Q−2N−15B ≥ h(v_end)−h(v_start)
11Q+47N−105B ≥ k(v_end)−k(v_start).
```
Thus the exact stationary lower envelope of average quotient at marked frequency x is
```
q_min(x)=max(1/2+15x/4, (105x−47)/11),    0≤x≤1.
```
It has just one corner, at (14/17,61/17). The point (0,1/2) comes from the cheap bounce through residues 1 and 2, the point (1,58/11) from an eleven-step cycle of singleton residues. The curves between are achieved in the stationary model by convex combinations of the corresponding cycles. If one wants long single walks rather than stationary mixtures, the finite residue graph is complete and joining the cycles costs only a bounded number of steps and a bounded quotient sum.

**Open-slab consequence.** In the first potential the adjusted edge price `4t−2−15 mark(u)+h(u)−h(v)` is a nonnegative multiple of 15. On the 48-unit chart exactly 105 ordered transitions have zero adjusted price at their minimum quotient; every higher quotient adds at least 420. The range of h is 42. For N=345744867380 and Q≤259308653508, if B is k below the [parity-run cap](https://github.com/eliottcassidy2000/each-problem/blob/b1299511a113f3fdf29474da1bbb15617aa59922/gilbreath/three-loss-singleton-parity-run-count-veto.md) of 23049658619, the sum of adjusted prices is at most 29+15k. Hence at the cap **at most one step** may be outside the zero-price transition chart, and k below allows at most k+1. In particular any step above its minimum modular quotient is excluded when k≤26. This is complementary to the stronger counting bound from parity runs: the first potential alone without endpoints would permit one more counted singleton. It does not show that actual prime counts approach the cap.

## Certificate

Index the potentials by increasing units u mod 105:
```js
const W=105;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const U=Array.from({length:W},(_,i)=>i).filter(v=>gcd(v,W)===1);
const S=u=>+(gcd(u-1,W)>1 && gcd(u+1,W)>1);
const t=(u,v)=>((v-u+1+W)*53)%W;
const h=[-21,-19,-15,-7,-16,-12,-21,-19,-15,-24,-22,-16,-25,-36,-34,-30,-39,-37,-31,-42,-40,-36,-34,-24,-22,-12,-10,-6,-4,0,-9,-7,-1,-12,-10,-6,-15,-24,-22,-16,-27,-25,-19,-15,-24,-16,-27,-25];
const k=[-99,-41,-30,-8,-44,-33,-69,-11,0,-36,0,-14,-50,-39,-86,-75,-111,-53,-89,-78,-125,-114,-56,-81,-23,-48,0,0,-26,-15,-51,0,-29,-18,-65,-54,-90,-126,-68,-104,-93,-140,-71,-60,-96,-74,-63,-110];
let tight=0;
for(let i=0;i<U.length;i++)for(let j=0;j<U.length;j++){
 const u=U[i],v=U[j],q=t(u,v);
 const a=4*q-2-15*S(u)+h[i]-h[j],b=11*q+47-105*S(u)+k[i]-k[j];
 if(a<0||b<0||a%15)throw Error("potential");
 tight+=+(a===0);
}
if(tight!==105||Math.max(...h)-Math.min(...h)!==42)throw Error("slack");
const cycles=[[1,2,1],[1,4,11,16,19,26,29,34,41,64,71,76,79,86,89,92,97,1],
 [4,11,26,29,34,41,64,71,76,79,86,4]];
for(const [i,a] of cycles.entries()){
 let b=0,q=0;for(let j=0;j<a.length-1;j++){b+=S(a[j]);q+=t(a[j],a[j+1]);}
 if([a.length-1,b,q].join()!==["2,0,1","17,14,61","11,11,58"][i])throw Error("cycle");
}
```

The [mod-15 ordered-repeat veto](https://github.com/eliottcassidy2000/math/blob/3b5de84ebd96ad0902dca168ecbef39d5f85bb2e/research/gilbreath-three-loss-repeat-polygon-mod15_20261215.md) motivates keeping ordered transitions; the same proof idea applies to a different marked set. The [paired-history arithmetic](https://github.com/eliottcassidy2000/math/blob/bd78dd50de429c59397b2fc8d38d971fff090af6/research/pairing-clock-folded-time-and-two-mixed-state-law.md) similarly distinguishes return frequencies from a marked condition on transitions; neither transfers a probabilistic law for prime gaps.
