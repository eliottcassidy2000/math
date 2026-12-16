# Higher jets force a growing ternary wheel on the holes

For odd r=2k+1≥9, let N count all slots (including holes) between the extreme sites of a grade-r Newton switch whose payment is coprime to 6 and whose support has parity-optimal size 2^r. Define B=2^r+2·3^k. Then **N≥B**, ruling out the first admissible width B−1 from the [parity plus ternary phase screen](https://github.com/eliottcassidy2000/math/blob/0c5d80bc06b002140f09370b1b638e1a09381bf3/research/gilbreath-parity-minimum-units-ternary-aperture.md) at *every* odd grade at least nine.

More strongly, put q=3^a, where a≥0 is maximal with r≥4q−1−2a. With x=floor(B/3), let D be the distance from x to the nearest multiple of 2q. Then

    N ≥ B + max(0, ceil(3(D−4)/4)).

There are infinitely many grades where this adds a linear-in-r number of mandatory holes beyond the original phase test. A direct residue calculation often improves this simple distance bound, e.g. at grades 31, 33 and 35 it gives N≥B+2, B+1 and B+5 respectively. These are lower bounds, not placements. The key is to apply [the finer residue idea and exact arithmetic behind the two-residue Ferrers obstruction](https://github.com/eliottcassidy2000/math/blob/46ecdda2702931491d3701b80740952ed31e1ac2/research/gilbreath-two-residue-newton-exact-ferrers-denominator.md) to the *mostly untouched residue sheet of the complement*. We do not assume the holes themselves are a moment-zero switch.

## Moment vanishing propagates to a deeper address

Write P(z)=Σ p_j z^j=(z−1)^r Q(z). Translate the interval to start at zero and choose the overall sign so each selected p_j=(−1)^j. If E=z d/dz, then E^h P(ω) has valuation at least r−h at π=1−ω for h<r, where ω is a primitive cube root. Indeed every derivative term in E^h removes at most h factors z−1. Also E^hP(1)=0. Put S_i(h)=Σ_(j≡i mod 3) p_j j^h. These three integers sum to zero and their ω-linear combination has π-valuation ≥r−h. Comparing the coefficients of 1,ω and then their sum, as in the phase screen, gives

    3^floor((r−h−1)/2) divides S_i(h) for every i.

For h≤q−1, the polynomial 3^h h! binom((j−i)/3,h) has integer coefficients. Each of the corresponding projected binomial moments in the quotient address (j−i)/3 is therefore divisible by three as soon as

    floor((r−h−1)/2) ≥ h + v_3(h!) + 1.

The right side is increasing and the left side decreasing in h. At h=q−1, Legendre's digit formula gives v_3(h!)=(q−1−2a)/2, so the displayed condition is precisely guaranteed by r≥4q−1−2a. These binomial test functions modulo 3 depend only on quotient address mod q. For instance (1+X)^q=1+X^q mod 3 proves this directly for h<q. Their q-by-q sample matrix on 0,…,q−1 is unit triangular. Thus **the signed selected count in every residue modulo 3q is divisible by three**. No density or independence statement is used.

## Why the first width fails even when the coarse wheel ties

At N=B−1 ≡1 mod 6, the full interval has signed coarse histogram (1,0,0). Its missing-site budget is 2·3^k−1. The selected histogram has exact odd-grade phase, so the only way to fit that budget is d=3^k(1,−1,0) or d=3^k(1,0,−1). Indeed a nonminimal phase has weight at least 4·3^k, and equality in the norm subtraction forces the positive entry at residue zero. In either case **no site of the third residue is removed**, because all holes are used to attain the minimal net counts in the two nonzero classes.

Write N=6u+1. In the untouched class i=1 or 2 the signed first moment is ±3u, by pairing consecutive entries of its quotient address. But the derivative divisibility condition requires 3^(k−1) to divide this moment. Here u=(4^k−1)/3+3^(k−1); the elementary lifting valuation v_3(4^k−1)=1+v_3(k) yields v_3(u)=v_3(k)<k−2 for k≥4. This rules out N=B−1.

## Charge additional holes on a growing residue wheel

For N<B+q+2 the original phase cost still forces d=3^k(e_p−e_n) for distinct p,n in {0,1,2}, since a nonminimal phase demands H≥4·3^k−3. Let o be the other residue. Write T_i for the full interval's signed histogram modulo 3. The nonzero classes require at least 2·3^k−T_p+T_n holes. In class o, let L_o count all sites of the interval in that class. On further reducing its quotient address modulo q, each signed total is 0 or ±1; any nonzero entry now needs a hole to attain divisibility by 3. The number of nonzero entries is exactly dist(L_o,2q Z): full blocks of 2q cancel in pairs and the leftover block fills classes before canceling them. This lower bound applies even though the net selected count in class o is zero. Hence the explicit necessary test is

    N−B ≥ min_(p≠n) [ −T_p+T_n + dist(L_(3−p−n), 2q Z) ].

For j=N−B≥0, each L_i differs from floor(B/3) by at most j/3+2. Since distance is one-Lipschitz and −T_p+T_n≥−2, the simpler claimed estimate follows. If j≥q+2 the simpler estimate already holds trivially.

For the infinite-family statement, hold q=3^a fixed and choose k in a block of q consecutive integers where r=2k+1 has this maximal q and k≥a+1 (e.g. k=2q,…,3q−1 for large q). Then floor(B/3)=2(4^k−1)/3+2·3^(k−1). The second summand is 0 mod 2q. The map k↦(4^k−1)/3 mod q is bijective on this block: the valuation of the difference for two indices is exactly v_3(k₁−k₂). Thus the first summand runs over every even residue mod 2q. Some k has D≥q−1, and q is comparable to r along those k.

## Exact numerical replay

The code evaluates the finite phase-based inequalities and verifies that the first derivative forbids the endpoint at 50 consecutive odd grades. It is not an exhaustive search of physical masks and does not replace the general proof.

```js

const pow=(a,k)=>BigInt(a)**BigInt(k);
function qFor(r){let q=1,a=0;while(r>=12*q-1-2*(a+1)){q*=3;a++;}return q;}
function wheel(N,q){const b=Number(N%BigInt(6*q)),T=[0,0,0],O=[0,0,0],X=Array(3*q).fill(0);
 for(let j=0;j<b;j++)X[j%(3*q)]+=j%2?-1:1;
 X.forEach((x,j)=>{T[j%3]+=x;O[j%3]+=Math.abs(x);});return {T,O};}
function check(r){
 const k=(r-1)/2,s=pow(3,k),B=pow(2,r)+2n*s,q=qFor(r);
 if(r<9)throw Error("range");let j=-1;
 for(;;j++){
  const {T,O}=wheel(B+BigInt(j),q);let floor=10000000;
  for(let p=0;p<3;p++)for(let n=0;n<3;n++)if(p!==n)floor=Math.min(floor,-T[p]+T[n]+O[3-p-n]);
  if(j>=floor)break;
 }
 let A=(B-2n)/3n,ret=Number(A%BigInt(2*q));const dist=Math.min(ret,2*q-ret);
 if(j<Math.max(-1,Math.ceil(3*(dist-4)/4)))throw Error("lower");
 // At width B-1 the phase forces complete untouched residue 1 or 2.
 const q0=(B-2n)/6n; if(3n*q0%pow(3,k-1)===0n)throw Error("first derivative");
 return {r,q,wheelExtra:j,combinedExtra:Math.max(j,0),d:dist};
}
const rows=Array.from({length:50},(_,j)=>check(9+2*j));
console.log(rows.slice(0,20));
```
