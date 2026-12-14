# Odd-prime cone lifts and signed path interference

The [full-cone binary midpoint theorem](https://github.com/eliottcassidy2000/math/blob/d936ef8de55c3214aae85d41459f21c69ac88317/research/gilbreath_full_cone_midpoint_binary_lift_actual_primes_20261214.md) gives Rule 90 plus an interior source. The prime-odd version retains a signed transport term that cannot always be gauged away.

## What bit a single lift needs

For a prime p (including 2), knowing the low entire cone mod M and the lifted top row mod pM suffices, gate by gate, up to a comparison sign exactly when
```
M | 2a       and       pM does not divide 2a,
```
where a is the signed parent difference. Compute the two lifted candidates ±a and filter by the low output. They are otherwise either identical at high precision or distinguishable at low precision. In a p-adic stack with moduli M p^j, a nonzero difference qualifies at most once, at v_p(2a)=v_p(M)+j, assuming its fixed prime-to-p divisor condition. For odd p and M=p^j, the queried gates are precisely those with nonzero difference of valuation j, not the binary halfway sites.

## Forced signed difference evolution

Take two entire cones X,Y that match mod M and let e=(X−Y)/M mod p. At one gate set a=X_right−X_left and b=Y_right−Y_left, σ=sign(a), τ=sign(b); at a tie use the other sign, or + if both tie. Then exactly
```
e_child = σ (e_right−e_left) + (σ−τ)b/M mod p.
```
The source is integral because the two cones agree mod M both before and after the gate. For opposite strict comparisons its coefficient is ±2b/M, and it is visible exactly at the marked valuation above. This is a signed path sum over F_p, not ordinary Rule 90. At p=2 the signs disappear and it becomes the binary result.

One cannot in general convert the homogeneous part to an unsigned Pascal rule by multiplying each vertex by a sign. Consider the diamond from a middle parent of three adjacent entries to the next apex. Its two path products have ratio equal to the product of the signs at the two middle gates (the fixed left-minus/right-plus signs contribute the same factor to both paths). Vertex sign changes cancel in this ratio. If the middle signs are opposite, the two path products cancel rather than adding to ±2 for odd p. Such a strict diamond occurs on the actual consecutive primes (19,23,29,31), with half-gaps (2,3,1), first signed differences +1,−2, and final signed difference +1. This is a local obstruction to a uniform Pascal coefficient, not an asymptotic prime model.

## Actual one-source mod-3 lift

Take the following consecutive-prime packets:
```
330791, 330793, 330821, 330823, 330839, 330853
251609, 251611, 251621, 251623, 251639, 251653
```
They agree labelwise mod 18, so the top error is zero mod 9. Every half-gap difference entry agrees mod 3. There is a single source mod 3, at row 2 column 1 with parent differences −6 and +3. In the normalized lift its value is 1 mod 3. It then produces the error row (1,−1) mod 3, and the final signed comparison doubles it to 2. The actual apices are 6 and 0. This is a certified odd-place digit ambiguity; note that both apices are divisible by 3 at the base layer but only one is divisible by 9. It concerns interior prime windows, and says nothing about maximum run lengths or the prime-2 wall.

```js
const P=[330791,330793,330821,330823,330839,330853],Q=[251609,251611,251621,251623,251639,251653],M=3,p=3;
const mod=(v,m)=>(v%m+m)%m;
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const sg=(x,y)=>Math.sign(x)||Math.sign(y)||1;
function prime(n){if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;}
for(const L of [P,Q]){const B=[];for(let n=L[0];n<=L.at(-1);n++)if(prime(n))B.push(n);if(B.join()!==L.join())throw Error("prime");}
if(P.some((v,i)=>(v-Q[i])%(2*p*M)))throw Error("prime labels");
const gap=L=>L.slice(1).map((v,i)=>(v-L[i])/2);
let a=gap(P),b=gap(Q),src=[],E=a.map((v,i)=>mod((v-b[i])/M,p));
for(let t=1;a.length>1;t++){
 const X=D(a),Y=D(b);
 if(X.some((v,i)=>(v-Y[i])%M))throw Error("base trace");
 E=E.slice(1).map((v,i)=>{
  const A=a[i+1]-a[i],B=b[i+1]-b[i],u=sg(A,B),w=sg(B,A),h=(u-w)*B/M;
  if(!Number.isInteger(h))throw Error("source divisibility");
  if(mod(h,p))src.push([t,i,A,B,mod(h,p)]);
  return mod(u*(v-E[i])+h,p);
 });
 if(E.some((v,i)=>v!==mod((X[i]-Y[i])/M,p)))throw Error("error trace");
 a=X;b=Y;
}
if(a[0]!==6||b[0]!==0||JSON.stringify(src)!=="[[2,1,-6,3,1]]")throw Error("witness");

```
