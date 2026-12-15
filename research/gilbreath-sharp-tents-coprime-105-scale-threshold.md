# Every sharp tent at width 67 or larger loses coprime scales

For the sharp signed tent with parameter q, there are 2q+3 half-gaps. If q≥32 and s is coprime to 105, **no entrance and no translation can keep all labels prime to 105**. For prime torsion parameters this applies from q=37. The local threshold is exact: q=31 admits a literal 105-wheel witness with scale 1, entrance 1 and initial half-gap 93. This extends the [joint 3×5 entrance obstruction](https://github.com/eliottcassidy2000/math/blob/6163f3210a5eb6a8d0bc032102b5df6bf9b42f37/research/gilbreath-sharp-tents-joint-wheel-coprime-scale-obstruction.md) to a width-independent ban with the 7-wheel present.

Consequently for q≥37 prime, every actual sharp tent starting above 7 has 3, 5 or 7 dividing its scale. If the scale is a prime power, its base must be one of those three. For q≥53 with q≡1,13,17 mod 30 the earlier 15-wheel result also excludes powers of 7. These consequences do not even require consecutive primes, and do not say a prime tent exists at the remaining scales.

## Finite prefix proof

Normalize the unit entrance to 1 in Z/105, leaving the normalized scale r any of the 48 units. Fix the normalized initial half-gap m. Keep the pair (z,t) of relative height and label modulo 105. Start after the two initial zero-height gaps, with t=1+4m and both successive labels checked. One signed step h updates z to z±h and t to t+2(m+rz). Discard t if not a unit. In this representation every sign and translation is attached to the same whole walk; no matching of independent wheel witnesses is allowed.

Every unit phase is killed by the rising prefix with steps 1 through 37. The maximum exact death depth is 37, attained at r=13 and 92. Any wider walk begins with that same prefix. Full palindrome replay eliminates q=32 through 36. At q=31 the literal witness uses the 62 binary signs of 1016953175445090787, read most significant first including leading zeros, with one meaning plus. Its unnormalized height minimum is −70, so the half-gaps with initial value 93 are positive and have minimum 23. Set the entrance to 1 only modulo 105, not as a claim that the integer 1 is prime.

```js
const P=105,Q=P*P,mod=(x)=>((x%P)+P)%P,good=t=>t%3&&t%5&&t%7;
const U=Array.from({length:P},(_,i)=>i).filter(good);


function full(r,q){
 const M=Array.from({length:P},(_,i)=>i).filter(m=>good(mod(1+2*m))&&good(mod(1+4*m)));let F=M.map(m=>new Set([mod(1+4*m)]));
 for(let i=1;i<=2*q+1;i++){
  if(!F.some(a=>a.size))return false;
  const h=Math.min(i,2*q+1-i);
  F=F.map((set,j)=>{const m=M[j],out=new Set();for(const k of set){const z0=(k/P)|0,t0=k%P;for(const d of [-h,h]){const z=mod(z0+d),t=mod(t0+2*(m+r*z));if(good(t))out.add(P*z+t);}}return out;});
 }
 return F.some(a=>a.size);
}

const survivors=[];for(let q=32;q<=36;q++)if(U.some(r=>full(r,q)))survivors.push(q);
if(survivors.length)throw Error("late completion");
function dead(r){
 const M=Array.from({length:P},(_,i)=>i).filter(m=>good(mod(1+2*m))&&good(mod(1+4*m)));let F=M.map(m=>new Set([mod(1+4*m)]));
 for(let q=0;q<=150;q++){
  if(!F.some(a=>a.size))return q;
  const h=q+1;
  F=F.map((set,j)=>{const m=M[j],out=new Set();for(const k of set){const z0=(k/P)|0,t0=k%P;for(const d of [-h,h]){const z=mod(z0+d),t=mod(t0+2*(m+r*z));if(good(t))out.add(P*z+t);}}return out;});
 }
 return null;
}

const deaths=U.map(r=>dead(r));
if(deaths.some(x=>x===null)||Math.max(...deaths)!==37)throw Error("prefix cutoff");
const word=1016953175445090787n;
let min=0,z=0,t=1;
for(let i=0;i<64;i++){
 if(i>=2){const j=i-1,h=Math.min(j,63-j);z+=h*(i===63?1:((word>>BigInt(63-i))&1n)?1:-1);}
 min=Math.min(min,z);t=mod(t+2*(93+z));if(!good(t))throw Error("bad literal word at "+i);
}
if(min!==-70)throw Error("bad normalization");
console.log("all checks pass");
```
