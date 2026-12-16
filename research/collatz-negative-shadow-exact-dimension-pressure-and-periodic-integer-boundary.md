# Exact dimension-pressure formula for low-cost negative inverse roots

The [disjoint-cylinder census through depth 15](https://github.com/eliottcassidy2000/math/blob/ef315cb4e6246da6c834d0dc914dacb730d06b46/research/collatz-negative-shadow-dense-cantor-lower-dimension.md) gives lower bound 0.88429… at the height-neutral cutoff. This note turns the finite profile into an exact limiting spectrum, improves the certified numeric lower bound, and identifies all positive integer roots **strictly below** the height-neutral rate.

Use the negative-rail magnitude inverse with one odd step and total cost a≥1, N↦(2^a N+1)/3. An h-word maps its endpoint back to its root by composing g_a(z)=(3z−1)/2^a. Its image is one complete residue ball mod 3^h; no terminal restriction is placed on z∈Z₃. Define c_h(B) as the least cost of any word realizing the whole ball B, and A_h(s) as the number of these distinct balls with c_h≤s h. For a unit root z, L_z(h)=c_h of its depth-h ball. All unit balls are represented: of the first two possible exponents of the prescribed parity, at least one leaves a unit, and both cost at most four.

## Exact spectrum

For 1<s<∞ the following three quantities are equal:
```
dim_H {z : liminf_h L_z(h)/h ≤ s}
 = dim_H {z : liminf_h L_z(h)/h < s}
 = F(s) := lim_h [log A_h(s)]/(h log 3)
          = sup_h [log A_h(s)]/(h log 3).
```
Here the strict and weak sets can differ, only their dimensions agree. The function F is nondecreasing, concave and continuous for s>1, and F(1)=0.

*Concatenate actual cylinders.* Choose one cheapest word for each counted ball. Prefix composition gives disjoint residue cylinders whenever the first blocks differ, and within one first block the second cylinders are disjoint by injectivity. Thus A_(h+k)(s)≥A_h(s)A_k(s), giving the limit and supremum. Repeating a fixed palette produces a disjoint self-similar set of the claimed dimension lower bound. Concatenating multiple full blocks at two different thresholds, with relative lengths tending to the desired convex weight from the side that makes the total cost no greater than its target, gives concavity. More explicitly, for s₁<s₂ and s=θs₁+(1−θ)s₂ choose the block counts so the s₁ proportion is ≥θ and tends to θ. The products of the two palette sizes then give F(s)≥θF(s₁)+(1−θ)F(s₂). Since F is bounded, this proves continuity in the interior. The all-ones word gives F(1)=0 and ordinary composition counting gives the limit zero as s decreases to 1.

*Cover without identifying overlapping words.* For ε>0, roots in the weak set lie in infinitely many covers with at most A_h(s+ε) balls of radius 3^(−h). For any d>F(s+ε) the d-content tail is a convergent geometric series, proving the upper bound. Continuity as ε goes to zero gives F(s), and palettes at any lower threshold give the same lower bound for the strict set by continuity from below.

There is also an exact pressure formula. For λ≥0 let
```
P(λ)=lim_h (1/h) log Σ_B exp(−λ c_h(B)).
F(s)=(1/log 3) inf_(λ≥0) [P(λ)+λ s].
```
Supermultiplicativity gives the pressure limit because concatenating two cheapest words bounds the cost of their new whole cylinder. To see duality directly, group the finite sum by integer cost ≤4h. The largest cost bin bounds it up to a factor 4h+1, and replacing the individual bin size by A_h(j/h) bounds P from above by sup_u(F(u)log 3−λu). The reverse inequality follows by keeping all states of cost ≤uh. Concavity and monotonicity of F give the stated dual by a supporting line at interior s. Thus the relevant bulk object is the entropy of **distinct residue balls**, not the word count of all programs.

## A stronger finite lower bound

At depth 16 the multiplicities at costs 16,…,36 are
```
1,16,120,680,3046,11443,37242,107344,276976,641896,
1330596,2436447,3850023,5084128,5419856,4551778,2983068,
1458105,446797,57070,1182.
```
Give each counted ball of cost 16+j type weight 49247^j·100000^(20−j). If W is the total and T the weighted sum of j, its mean cost is 16+T/W, with 9.359<T/W<9.3594. As in the earlier superblock construction, multinomial type entropy gives [log(W/100000^20)+(T/W)log(100000/49247)]/(16 log3)>0.8870. The last comparison and the strict height-neutral guard are checked with integers in the replay below. Therefore at s=log₂3 the lower bound rises above 0.8870, while the entropy upper bound 0.94995553… is unchanged.

```js
let row=new Uint8Array([0]),oldWorst=0,H;
for(let h=1;h<=16;h++){
 const m=3*row.length,cap=oldWorst+4,next=new Uint8Array(m);
 next.fill(255); H=Array(cap+1).fill(0);let worst=0;
 for(let r=1;r<m;r+=3)for(let j=0;j<2;j++){
  const R=r+j;let a=1+j,x=((a===1?2:4)*R)%m,best=cap;
  for(;a+h-1<=best;a+=2){
   const y=((x+1)/3)%row.length;best=Math.min(best,a+row[y]);x=(4*x)%m;
  }
  next[R]=best;H[best]++;worst=Math.max(worst,best);
 }
 row=next;oldWorst=worst;
}
const a=49247n,b=100000n;
let W=0n,T=0n;for(let j=0;j<=20;j++){
 const w=BigInt(H[16+j])*a**BigInt(j)*b**BigInt(20-j);
 W+=w;T+=BigInt(j)*w;
}
if(!(9359n*W<1000n*T&&10000n*T<93594n*W&&2n**253594n<3n**160000n))throw Error("mean");
if(!(W**1000n*b**9359n>b**20000n*a**9359n*3n**14192n))throw Error("entropy");
```

## The genuinely discrete boundary

For a fixed positive integer unit root N not on a minus-rail cycle, every legal reverse path from N is nonrepeating (a repetition implies its eventual forward destination N is periodic). Its h odd magnitudes are distinct and at least 3. If the total cost is L and final magnitude X, the [same product estimate as for first-spill shadows](https://github.com/eliottcassidy2000/math/blob/4d504d6fba76474992517cd7d5664b65e6f8a889/research/collatz-first-spill-negative-shadow-unbounded-length-exclusion.md) gives X≤N·2^L·3^(−h)/P_h, with P_h=∏_(j=1)^h(1−1/[3(2j+1)]) of order (1+h)^(−1/6). Since X≥1, necessarily
```
L ≥ h log₂3 − (1/6) log₂(1+h) − log₂ N − O(1).
```
In particular no positive integer non-cycle root has strictly subcritical liminf. Conversely every positive integer on a minus-rail cycle follows that cycle backward, and its inverse homogeneous multiplier per full loop is strictly below one: the positive affine corrections make the actual return equal to its input. Its cost rate is strictly below log₂3. Thus among positive integer unit roots the **strict** low-cost set consists exactly of periodic roots, even though it has the same Hausdorff dimension as the weak set. The critical equality case, including its relevance to the named root N=2, is not decided.

### Depth-17 extension

The same compact census at depth 17 gives the entries at costs 17 through 38:
```
1,17,136,816,3861,15298,52495,159658,435846,1074304,2389658,4761849,8361208,12600781,15760908,15836171,12514977,7687179,3441078,909538,86553,1110
```
Using weights 49025^j·100000^(21−j), write W for the total and T for the weighted sum of j. Exact comparisons give 9.944<T/W<9.9443 and 2^269443<3^170000. The inequality W^2000·100000^19888 > 100000^42000·49025^19888·3^30243 gives the improved certified dimension **greater than 0.8895**. All other bounds are unchanged.
