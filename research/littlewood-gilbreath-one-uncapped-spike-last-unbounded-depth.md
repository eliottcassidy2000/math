# One uncapped half-gap: 127 is the last unbounded depth with cap five on the background

This sharpens the depth-63/64 [one-spike construction](https://github.com/eliottcassidy2000/math/blob/b7f049629a4d73ba3cf3e424ca966e81608c72b4/research/gauss-gilbreath-one-spike-admissible-depth-63-64.md). Under all-prime offset admissibility, with every other half-gap at most five, a single free half-gap can produce arbitrarily high apex values at depth **127**, but at no higher depth. At depth **128** a specific admissible spike family still gives **5**. This is about admissible gap shapes, not an occurrence on consecutive primes; only the upper bound transfers to actual windows starting above 19.

## One wheel bounds each arm separately

If a capped word passes the odd primes through 19, use CRT to translate the omitted residue for each prime to zero (use half-offsets; multiplication by 2 is invertible). All positions then lie among the reduced residues mod 4,849,845. The word cannot cross a wheel gap greater than 5: even skipping reduced residues could only increase that gap. Between such breaks the exact maximum is 84 reduced residues, i.e. **83 gaps**. The cyclic wheel replay below checks all 1,658,880 reduced residues, including the wrap. Both ordinary arms of a one-spike admissible word therefore have lengths l,r≤83. This remains necessary when at least one arm is empty.

The eventually affine apex slope is binom(l+r,l) mod 2 by the one-spike Rule 90 identity. It is 1 exactly when l&r=0, where & is bitwise AND. If the lengths have disjoint bits their sum is at most 127, since both are below 128. For depths above 127 the slope is zero in every feasible background. There are finitely many backgrounds (letters 1 through 5) at any such depth, so the intercepts and all pre-affine portions together give a uniform finite bound as the spike grows. No admissible input exists beyond depth 166 in this restricted model, simply because the two arms have at most 83 gaps each.

## Attainment and the next dyadic row

Take the 64-gap half-gap word
```
4512334245423343533432334212151513515333424543212453124332124545
```
of sum 198. Its 65 sites miss a residue at every prime, by direct checks through 61 (larger primes have more residues than sites). Put it on both sides of H, and choose 198+H a positive multiple of the product of odd primes through 127. The left and right site sets coincide modulo each prime in the product; primes above 127 are at least 131 and cannot be exhausted by 130 sites. This gives infinitely many fully admissible spike values. With the last right gap removed, l=64,r=63 and the apex is H−71 for H≥71. Keeping the full right arm gives l=r=64 and apex 5 for H≥76. The spike location, the second arm and the finite intercept are not erased by the proof of boundedness above 127.

More generally, if L≥1 is the maximal all-wheel admissible ordinary-arm length under a specified fixed background cap, the last unbounded depth for a single spike is (2^{1+\lfloor\log_2 L\rfloor}-1). For the lower bound take an admissible capped arm of length (2^{\lfloor\log_2 L\rfloor}), duplicate it, truncate one copy by one place and use the same CRT alignment (include every prime no larger than the total site count). The upper bound is the disjoint-bit argument. Consequently one only needs to bracket L between two consecutive powers of two, not compute it exactly.

```js
function wheel(){
const Q=[3,5,7,11,13,17,19];let M=1,S=[0];
for(const p of Q){const T=[];for(let k=0;k<p;k++)for(const x of S){const y=k*M+x;if(y%p)T.push(y)}S=T;M*=p;}

let cut=S.findIndex((x,i)=>i&&x-S[i-1]>5),run=0,max=0;
for(let k=1;k<=S.length;k++){
 const i=(cut+k)%S.length,j=(i+S.length-1)%S.length;
 if(S[i]-S[j]+(i===0?M:0)>5){max=Math.max(max,run);run=0;}
 else run++;
}
if(M!==4849845||S.length!==1658880||max!==83)throw Error([M,S.length,max]);
}
wheel();
function compile(A){let R=A.map(v=>v===null?[1,0]:[0,v]),K=0;
 while(R.length>1){const T=[];for(let i=0;i<R.length-1;i++){
  const [a,b]=R[i],[c,d]=R[i+1];
  if(a===c)T.push([0,Math.abs(b-d)]);
  else {const k=a?b-d:d-b;T.push([1,k]);K=Math.max(K,-k);}
 }R=T;}return [...R[0],K];}
const A=[..."4512334245423343533432334212151513515333424543212453124332124545"].map(Number),P=[0];for(const x of A)P.push(P.at(-1)+x);
function prime(x){for(let j=2;j*j<=x;j++)if(x%j===0)return false;return x>=2}
if(A.length!==64||P.at(-1)!==198)throw Error("arm");
for(let p=2;p<=P.length;p++)if(prime(p)&&new Set(P.map(x=>(2*x)%p)).size===p)throw Error(p);
if(String(compile([...A,null,...A.slice(0,63)]))!=="1,-71,71"||
   String(compile([...A,null,...A]))!=="0,5,76")throw Error("spike");
```
