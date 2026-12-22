# Exact 11/5 and 13/6 adversarial reveal rates; 13-digit improvement
2026-12-22. Extends [the sharp 8–10 digit game, which left 11 digits open](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/collatz-negative-shadow-sharp-eight-nine-ten-digit-rates.md), [Kaczynski's horizon fold](https://github.com/eliottcassidy2000/math/commit/01643ab0c6f485f3711262accfd87d7c5be32257), and [Cauchy's 12-digit policy](https://github.com/eliottcassidy2000/math/commit/13d391c05cb1339e8c87be4e31cfa9163e22b83f).

## Exact lower as well as upper rates

On negative magnitudes inverse y→(2^a y+1)/3, with unit final residue, put p=3^k,q=p/3. A revealed unit x mod p chooses a≥1 so next address z=(2^a x+1)/3 mod q is a unit. The new ternary digit adversarially selects z,z+q,z+2q. Let V_h(x) be game cost with charge 6a−13 and V_0=0. The operator T is monotone and commutes with addition of constants. Full circular min over all a is exact because offsets beyond a full doubling period have cheaper copies with the same next lift set.

Verified on every unit state:

|digits|exact equality|sharp raw rate|
|---:|---|---:|
|11|V_93=V_63+6|11/5|
|12|V_84=V_72|13/6|

Thus the 11-digit lower rate is closed. Twelve digits are genuinely needed to reach 13/6 within this reveal model. Exact ordinary 12-digit terminal initialization (last step can leave a nonunit) gives V_141=V_129, maximum charge20; unit maximum24. This independently matches [Shannon's sharp intercepts](https://github.com/eliottcassidy2000/math/commit/bbfb2072a8b870f27d2c8ebbd54a998300299830). Exact translated equality, not just upper domination, yields both adversarial lower and controller upper for arbitrary remaining depths by telescoping and bounded finite remainders.

This lower applies to the digit-reveal game, even with history of revealed digits and nonstationary controller. Each fresh lift can actually be prescribed: for every chosen a, multiplication by 2^a permutes the new unknown digit modulo3. Thus any finite adversarial sequence is compatible with an initial positive integer lift. It is NOT a pointwise lower for one named integer or for an algorithm inspecting additional digits.

## Thirteen digits

Use Riemann/Neményi's pairing of the 2-shore x with 2x on the 1-shore. For positive horizon the value on the former is exactly one raw step larger, since its eligible a is even ≥2 and a−1 on the partner gives the identical set of next lifts. On powers Y_j=2^j mod p, store only even indices. The odd Y_(2i+1) pairs with Y_(2i+2). After the adversarial max of the three lifts has been done, take the full circular suffix minimum over odd destinations, including j=2i+1. Direct all-action full replay agreed on every state for k=5 through20 horizons.

At 13 digits this is 531,441 half-circle entries. Exact raw maxima through 240:

| h | worst cost |
|---:|---:|
|1|4|
|6|17|
|10|25|
|60|132|
|120|261|
|180|389|
|215|464|
|220|475|
|221|477|
|222|479|
|228|492|
|234|505|
|235|507|
|240|518|

The best tested finite block uses 235 odd inverses and at most 507 shortcut steps. For all r<235 the maximum 235W_r−507r is 953. Consequently concatenation and the terminal remainder prove

    L ≤ floor((507h+953)/235)

for every h, with leading slope 2.1574468085, beating 13/6. This is an upper, not yet a matching 13-digit lower or optimum.

Replay (exact integer JS; raw translated vector equivalent to charge by V_h=6Q_h−13h):
```js
function game(k,H){
 const p=3**k,q=p/3,P=2*q,Y=new Int32Array(P),R=new Int32Array(p);
 let y=1;
 for(let j=0;j<P;j++){Y[j]=y;y=2*y%p}
 for(let i=0;i<q;i++){R[Y[2*i]]=i;R[Y[2*i+1]]=(i+1)%q}
 let Z=new Int32Array(q);Z.fill(-1);
 for(let i=0;i<q;i++){let z=((Y[2*i+1]+1)/3)%q;if(z%3)Z[i]=z}
 let V=new Int16Array(q),W=new Int16Array(q),A=new Int32Array(q),hist=[0],snapshots={};
 for(let h=1;h<=H;h++){
  let best=1e9;
  for(let i=0;i<q;i++){
   let z=Z[i];if(z<0){A[i]=1e9;continue}
   let extra=h===1?0:(z%3===2?1:0);
   let v=Math.max(V[R[z]],V[R[z+q]],V[R[z+2*q]])+extra+2*i+1;
   A[i]=v;best=Math.min(best,v)
  }
  best+=P;let max=0;
  for(let i=q-1;i>=0;i--){best=Math.min(best,A[i]);W[i]=best-2*i;max=Math.max(max,W[i])}
  [V,W]=[W,V];hist.push(max+1);
  if([63,72,84,93].includes(h)&&k<13)snapshots[h]=V.slice()
 }
 return {hist,snapshots}
}
for(let [k,j,h,delta] of [[11,63,93,66],[12,72,84,26]]){
 let s=game(k,h).snapshots;
 if(!s[h].every((v,i)=>v===s[j][i]+delta))throw Error("no exact return")
}
let hist=game(13,240).hist;
if(hist[235]!==507||Math.max(...hist.slice(0,235).map((v,h)=>235*v-507*h))!==953)throw Error("bound")
```

Distinct positive endpoints agreeing mod 3^(h+1) can use the same selected word, retaining unit terminal; use negated residue addresses for the plus rail. If only mod3^h agreement is given the last unit condition can be dropped. This bounds a physical transport, not descent.

Archive routes: [Berggren inverse circle at 27](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) gives doubling order; [October SL2 cat-map Pisano audit](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/04-computation/experiments/catmap_modular_20261022/audit_S55/a_pisano.py) distinguishes full vector returns; [Gilbreath adaptive collision stopping cover](https://github.com/eliottcassidy2000/math/commit/3975555b9a6642408a785b74aa59742d13adfbbf) charges every possible observed address, not average favorable ones.
