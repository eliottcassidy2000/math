# Closing the two new positive-basin survivors b=385,511 with marked global unit phases

22 December 2026. Extends [Heraclitus's negative-basin census through 1024](https://github.com/eliottcassidy2000/math/blob/084e9691a18766e0a90eebe0fc6c73056bbd0fd0/research/heraclitus-fermat-skew-quartic-negative-terminal-census-1024.md) and [Weil's split-at-two unit theorem](https://github.com/eliottcassidy2000/math/blob/da423e74a7712d6d6af74845ecaa33aa92c79c3f/research/weil-fermat-skew-quartic-last-three-global-split-at-two-unit-obstruction.md).

**Theorem.** Both remaining positive-only coefficients b=385 and b=511 satisfy gcd(D_b(2^(n-1)), F_n)=1 for every n>=2, where D_b(T)=T^4+8T^3+bT²−8T+1 and F_n=2^(2^n)+1. Consequently 279 of the 298 new b≡1 mod3 in [133,1024] are globally certified for n>=4; 261 of the 298 are certified for every n>=2. The 19 negative-basin coefficients remain open in that catalogue. Not a proof of the five Fermat primes conjecture.

## 1. The proper-prime mark

Both coefficients have no negative terminal basin, using Heraclitus's exact finite inequality; the replay below checks it independently. His positive-basin theorem reduces any potential proper prime divisor q to one of TWO neighboring values, with
```
x=P_b(s)=64s³+64s²+bs−1=2^k, s>=1, I=b+64s(s+1),
q_-=1+64sx or q_+=1+64x(Ix−s−1).
```
For b≡1 mod3, I≡1+s(s+1) and x=Is−1. When k is odd, x≡2 mod3 forces s=0 or1 mod3. Then q_+≡0 mod3 for BOTH s=0 and s=1, and q_-≡0 mod3 at s=1. Thus the only possible proper prime in this odd-k case is q_- with **s=0 mod3**. This is critical: P_385(1)=512 is real, but both neighboring factors are divisible by3, not a prime-factor obstruction. No claim is made that this is its only integral dyadic cubic value.

For b385, a nine-prime subset of the previous wheel [1321,241,331,17,151,37,5419,29,113] suffices BEFORE imposing any parity or primality assumption. Their doubling periods are respectively 60,24,30,8,15,36,42,28,28. At modulus5040 exactly 48 possible k remain, all congruent to 9 mod12. Hence k is odd and divisible3. This justifies the preceding two-neighbor mark. For b511, modulo13 alone the possible k mod12 are {0,3,6,9}, so again 3|k.

## 2. No need for a norm-two prime generator

Put t=8s and f_b(X)=X³+8X²+bX−8. Both cubics are irreducible modulo3 (no root), and have signature (1,1), since f'_b has negative discriminant and the unique real root θ is in (0,1). Norm θ=8. At 2 the even root is simple modulo2, giving one unramified degree-one prime P, and θ is a unit at every other prime over2. Thus (θ)=P³. For integer t divisible8, alpha=t−θ has positive norm 8P_b(s)=2^(k+3) and ideal P^(k+3); no other prime over2 can divide it. With m=(k+3)/3 we have
```
alpha=θ^m eta,  eta a positive norm-one algebraic integer unit.
```
We already know 3|k, so this bypasses the potentially expensive question whether P itself is principal. The positive unit group is infinite cyclic by Dirichlet. Explicit units:
```
U_385=(8−θ)/θ^4,   Norm(8−θ)=f_385(8)=4096.
U_511=(8+θ)/θ^4,   Norm(8+θ)=−f_511(−8)=4096.
```
The numerator in each case has ideal P^12 (even-root prime only), so both ratios are positive integral units. No class-group or complete fundamental-unit search is needed.

## 3. b385: a COMMON 13-phase at two different rational primes

At 3, f is irreducible and the residue field is F27. At53 it splits with distinct roots 16,33,49, and the unit group of the quotient ring has exponent52. Projection by raising to the powers 2 and4 respectively lands in the exponent-13 unit groups. Write ph=θ^projection, pu=U_385^projection. In the polynomial basis 1,θ,θ²:
```
 q    ph           pu
 3    (0,0,1)      (2,1,0)
53    (42,14,50)   (1,12,39).
```
At3, pu is nontrivial, hence it has order13. If U_385=epsilon^r for a positive fundamental unit epsilon, then 13∤r. Therefore every positive unit eta=epsilon^l has the **same exponent j=l/r mod13 in BOTH projections**:
```
(t−θ)^projection = ph^m pu^j.
```
This is the joint compatibility absent from freely choosing an independent scalar s residue in each wheel.

At3, t=0 mod3 from the proper-prime mark. The thirteen possible pairs (m,j) modulo13 obey exactly j=7(1−m). At53, Norm(alpha)=8^m and m is even (k odd and divisible3). The order of8 mod53 is52. Enumerate t=0,...,52, even m mod52, j mod13. The norm and projected relation leave exactly the three pairs modulo13
```
(4,1), (11,10), (3,5).
```
None lies on j=7(1−m). This is a contradiction for all exponents, including arbitrarily high ones. Crucially an odd m would allow pair (1,0), so dropping the proper prime's 3-mark would spoil this argument.

## 4. b511: one odd dyadic root gives the contradiction

At2, f_511 has roots congruent to 0,1,7 modulo8: f(0) divisible8 and f'(0) odd; f(1),f(7) divisible16 and their derivatives 2 mod4, so the strict Hensel inequality proves the two odd roots congruent to the displayed values. Call the odd primes Q,R in that order. For U_511=(8+θ)/θ^4, its ordered pair of residues modulo8 is (1,7), because every odd fourth power is1 mod8. This unit is not a square, so it is an odd power of a fundamental positive unit. The positive-unit pair is therefore always (1,1) or (1,7) (exponent2 modulo8). The element θ^m has Q-residue1 at every m, whereas t−θ has Q-residue7. Contradiction. This proves the entire marked integer cubic lane b511, not merely the proper-prime case. The rational input t=1 gives norm512 and escapes P-support, as it must.

## 5. Exact compact replay

```javascript
const b=385;
function mod(x,p){return (x%p+p)%p}
function mul(x,y,p){let a=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)a[i+j]=mod(a[i+j]+x[i]*y[j],p);for(let i=4;i>=3;i--){a[i-1]=mod(a[i-1]-8*a[i],p);a[i-2]=mod(a[i-2]-b*a[i],p);a[i-3]=mod(a[i-3]+8*a[i],p);}return a.slice(0,3)}
function pow(x,k,p){let r=[1,0,0];for(;k>0n;k>>=1n){if(k&1n)r=mul(r,x,p);x=mul(x,x,p)}return r}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}function lcm(a,b){return a/gcd(a,b)*b}
function prime(p){for(let x=2;x*x<=p;x++)if(p%x===0)return false;return p>1}
function order(x,p){let v=1,d=0;do{v=v*x%p;d++}while(v!==1);return d}
function image(p,mark=false){let roots=0;for(let t=0;t<p;t++){let f=mod(((t+8)*t+b)*t-8,p);if(f===0){if(mod(3*t*t+16*t+b,p)===0)return null;roots++}}let P=BigInt(p),exp=roots===0?P**3n-1n:roots===1?P**2n-1n:P-1n;if(exp%13n||exp%169n===0n)return null;let th=[0,1,0],inv=pow(th,exp-1n,p),U=mul([8,p-1,0],pow(inv,4n,p),p);let ph=pow(th,exp/13n,p),pu=pow(U,exp/13n,p);let one=[1,0,0];if(pu.join()===one.join())return null;
let table=new Map;for(let m=0;m<13;m++)for(let j=0;j<13;j++){let z=mul(pow(ph,BigInt(m),p),pow(pu,BigInt(j),p),p).join();if(!table.has(z))table.set(z,[]);table.get(z).push([m,j]);}
let ord=order(8%p,p),g=Number(gcd(BigInt(ord),2n)),seen=new Set;let val=1,logs=new Map;for(let i=0;i<ord;i++){logs.set(val,i);val=val*8%p}
for(let t=0;t<p;t++){if(mark&&t!==0)continue;let f=mod(((t+8)*t+b)*t-8,p),l=logs.get(f);if(l===undefined||mod(l,g)!==0)continue;let z=pow([t,p-1,0],exp/13n,p).join();for(let [m,j] of table.get(z)||[]){if(ord%13===0&&m!==l%13)continue;seen.add(m*13+j)}}return {p,seen,ph,pu,ord,roots}}

function req(v){if(!v)throw Error("certificate")}
let r=image(3,true),s=image(53);
req(r.seen.size===13&&[...r.seen].every(z=>mod(z%13-7*(1-Math.floor(z/13)),13)===0));
req(s.seen.size===3&&[...s.seen].every(z=>!r.seen.has(z)));
req([16,33,49].every(t=>mod(((t+8)*t+385)*t-8,53)===0));
let ks=Array.from({length:5040},(_,k)=>k);
function phase(B,p){let seen=new Set(Array.from({length:p},(_,x)=>mod(64*x%p*x%p*x+64*x%p*x+B*x-1,p))),v=1,ok=[];do{ok.push(seen.has(v));v=v*2%p}while(v!==1);return ok}
for(let p of [1321,241,331,17,151,37,5419,29,113]){let a=phase(385,p);req(5040%a.length===0);ks=ks.filter(k=>a[k%a.length])}
req(ks.length===48&&ks.every(k=>k%12===9));req(phase(511,13).every((v,k)=>!v||k%3===0));
for(let x of [1,7]){req(mod(x**3+8*x*x+511*x-8,16)===0);req(mod(3*x*x+16*x+511,4)===2)}
for(let B of [385,511]){for(let h=1;h<=(B-3)/64;h++){let I=B-64*h;for(let y=1;(I-2)*y*y-2*y<=h;y++){let D=(I*y-1)**2-4*(y*y+y+h),z=Math.floor(Math.sqrt(Math.max(0,D)));req(!(D>=0&&z*z===D&&(I*y-1-z)%2===0&&(I*y-1-z)/2>=y))}}
 for(let n of [2,3]){let T=1n<<BigInt(n-1),F=(1n<<(1n<<BigInt(n)))+1n;req(gcd(T**4n+8n*T**3n+BigInt(B)*T*T-8n*T+1n,F)===1n)}}
console.log("both all-rung marked lanes closed",ks.length,[...s.seen].map(z=>[Math.floor(z/13),z%13]));
```

The preceding replay plus the stated ideal and unit arguments prove the theorem. For the final early rungs n=2,3 both gcds are1. The original catalogue count rises 277→279 for n>=4 and 259→261 for n>=2, leaving exactly the named 19 negative terminal basins.

Three newly inspected historical connections:
- [September fixed pointed Weyl unit module hides source torsion arms](https://github.com/eliottcassidy2000/math/commit/bcfbfa23d9b75ad94ebb96bda952dedb1f3a97ce): distinguishes a chosen unit-generated register from the full ambient module. Here the rank-one global positive-unit group justifies that a single nontrivial order13 unit image is enough; higher rank would not.
- [Common-phase delayed depth-four no-go](https://github.com/eliottcassidy2000/math/commit/8eea1a3e876cebe526e6d84038a21cfd5ff7a6e0): independently feasible local phases need not be globally compatible. Here the exact same j at 3 and53, not two arbitrary phases, closes the b385 lane.
- [Ogg's fifteen / Paley statistic / aliquot unit divisor as a carry](https://github.com/eliottcassidy2000/math/commit/eba0d17c7f6707780cce27e27ba59f2d44942ea6): retain the actual small arithmetic divisor rather than erase the mark. The new s≡0 mod3 proper-prime condition discards a real dyadic value without incorrectly excluding it from the cubic equation itself.

The next target is the negative Vieta basin (no zero coordinate from which the earlier Lucas factorization starts). This is still a narrow skew-quartic exclusion theorem and does not establish that every higher Fermat number is composite.
