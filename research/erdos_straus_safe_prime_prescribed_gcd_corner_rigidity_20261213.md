# Exact-gcd Erdős–Straus corners miss at most one square at the safe-prime boundary

Let p be an odd prime, x a proposed p-free first denominator, and ℓ=4x−p=2r+1 a safe prime with r an odd prime and ℓ≠p. Prescribe the exact common gcd D|x and set X=x/D. The [unitary-divisor criterion](https://github.com/eliottcassidy2000/math/commit/c7ea4b39699a68d5fd3fb6223f779d0800acda68) asks for a divisor w of X with gcd(w,X/w)=1, whose square is −X (two denominators divisible by p) or −pX (one denominator divisible by p). Each prime power exactly dividing X must go into w whole or not at all. This note settles the first boundary below the corner-coverage threshold, not the unrestricted conjecture.

Fix a primitive root g modulo ℓ. For each prime power Q exactly dividing X take a_Q=log_g(Q) modulo r; discard the zero marks and call the number remaining k. The squared residues of the corners are exactly g^(2s) for subset sums s of these k marks in F_r.

- If k≥r−1, every square residue occurs.
- If k=r−2 and two marks are not equal up to sign, every square residue still occurs.
- If k=r−2 and all marks lie in a single inverse pair ±a, exactly one square residue is missing: **the square in the pair {X,−X}**.

**Proof.** In the prime cycle any nonzero translation of a proper nonempty set adds at least one new point when united with the original set, since a nonzero translation generates the cycle. Start with {0} to get the r−1 threshold. If two marks a,b have b≠±a, the two together give four distinct residues 0,a,b,a+b. The other r−4 marks then fill the cycle. If instead u marks are +a and v are −a, their sumset is the interval [−v,u]a, of length u+v+1=r−1. The omitted point is (u+1)a, which equals half the total mark sum modulo r: 2(u+1)−(u−v)=u+v+2=r. Thus the omitted square is g raised to the even lift of log_g X modulo r. The two lifts differ by r, i.e. by multiplication by −1; since ℓ≡3 mod 4 exactly one lift is a square. The conclusion is independent of the choice of primitive root.

**Consequence for the two denominator patterns.** On the aligned boundary, a locally admissible two-multiple target −X always fails. A locally admissible one-multiple target −pX fails exactly when p≡±1 mod ℓ. In particular if both targets are square and p≠1 mod ℓ, the one-multiple pattern works while the two-multiple pattern fails. One must still locate a useful x and D, and locally nonsquare targets are never repaired by this argument.

For ℓ=11, p=349, x=90 and D=1 the powers 2,9,5 have marks 1,1,−1 in base-2 logs. The target −90≡9 is a square, but it is precisely the missing corner. For p=709, x=180 and D=2 the same X=90 has one-multiple target 1, hit by w=1, giving denominators 180, 11,602 and 740,323,620 with gcd 2. The identities follow by the unitary-divisor reconstruction.

## Exact replay

For r=3,5,11 this exhausts the nonzero mark multisets in both layers, 141,058 cases. There are exactly 60 missing targets, all the stated aligned ones.

```js
function verify(r){
 const mask=(1<<r)-1;
 const abs=a=>Math.min(a,r-a);
 let count=0,misses=0;
 function go(lo,budget,bits,total,A){
  if(!budget){
   count++;
   const aligned=A.every(a=>abs(a)===abs(A[0]));
   const expect=A.length===r-2&&aligned;
   const z=(total*((r+1)/2))%r;
   if(bits!==(expect?(mask^(1<<z)):mask))throw Error('corner');
   misses+=Number(expect);return;
  }
  for(let a=lo;a<r;a++){
   const rotated=((bits<<a)|(bits>>(r-a)))&mask;
   go(a,budget-1,bits|rotated,(total+a)%r,[...A,a]);
  }
 }
 go(1,r-2,1,0,[]);go(1,r-1,1,0,[]);
 return [count,misses];
}
console.log([3,5,11].map(verify));
```
