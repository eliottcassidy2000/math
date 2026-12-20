# Sharp reflection roof at every even Gilbreath depth

This extends [Fermat's four-row shared-center bound](https://github.com/eliottcassidy2000/abstract-structures/blob/584e70dfb77a22368e1417c56c136d0aa26ede68/abstract-concepts/gilbreath-shared-center-eight-widened-gaps.md). For arbitrary nonnegative inputs (a₀,…,a₂ₙ), let d_j=|a_j−a_(2n−j)| and write D for a row of absolute differences. Then

    D^(2n)(a) ≤ Σ_(j=0..n−1) [binom(2n−2,j)−binom(2n−2,j−2)] d_j,

taking negative binomial indices as zero. The middle input is not read. These coefficients are jointly sharp for every prescribed vector of nonnegative integer mismatches. The rows start (1), (1,2), (1,4,5), (1,6,14,14). The bound can also be started at a later row where the reflected mismatches are cheaper to certify; retaining the first folded mismatches at depth four gives exactly Fermat's refinement.

## Absorbing reflection axis and the ballot kernel

On each row, compare each left position with its right reflection, keeping only one copy of each pair. Adjacent absolute differences have reflected mismatch at most the sum of the two old mismatches, by the reverse triangle inequality. On an odd-length row the center matches itself, giving precisely zero there. At the last step the apex is the mismatch in the two-cell row. Its only nonzero backward parent in the preceding three-cell row is the left one, because the other index is the center. The remaining 2n−2 backward steps move an index by zero or one while staying strictly on the left of the reflection axis. At backward time r this is 2j−r≤1. By reflecting the paths which first reach 2, the count ending at index j is binom(2n−2,j)−binom(2n−2,j−2). This proves the bound.

## Simultaneous sharpness

Start from the palindrome a_i=B^|n−i| with B a sufficiently large positive integer. On the left of the center in every row, the leading term in B is B^(n−i) with coefficient one: in its two-parent comparison the leftmost parent dominates, while a parent exactly on the axis, if present, is zero in the palindrome after it first arises (and the initial center is 1). This proves the dominance inductively. Perturb only the left inputs, by the signed values (−1)^j d_j. For B sufficiently large, none of the strict comparisons producing a paired left or right cell changes sign. Signed reflected differences then update as z_i−z_(i+1), with zero on the axis, because the two reflected parent comparisons have opposite orientations in the unreflected ordering. The alternating signs are preserved, and every magnitude addition is attained. This proves equality for all d_j simultaneously, not just isolated coefficient sharpness.

## Consecutive-prime certificate with an entirely unread middle

The consecutive primes 131,137,139,149,151,157,163,167,173,179,181,191,193,197 give half gaps

    (3,1,5,1,3,3,2,3,3,1,5,1,2).

The inner five reflected pairs agree and the outer pair differs by one. At depth 12 the roof gives ≤1 for **every** nonnegative replacement of the central half gap. For integer replacements parity proves the value is exactly one: the only nonzero Pascal-supported indices on this row are 0,4,8,12, so the parity is odd independent of the center. This is a local bulk window, not a statement about the fixed prime-2 wall.

## Exact replay

350 simultaneous sharpness checks through depth 28, and the named prime window with every integer center 0,…,100.

```js
console.log((()=>{function bin(n,j){if(j<0||j>n)return 0n;let x=1n;for(let k=1;k<=j;k++)x=x*BigInt(n+1-k)/BigInt(k);return x;}
function apex(a){while(a.length>1)a=a.slice(1).map((v,i)=>v>=a[i]?v-a[i]:a[i]-v);return a[0];}
let cnt=0;for(let n=1;n<=14;n++)for(let j=1;j<=25;j++){const e=Array.from({length:n},(_,i)=>BigInt((i*17+j*31+i*j)%23)), B=2n**BigInt(2*n+10),a=Array.from({length:2*n+1},(_,i)=>B**BigInt(Math.abs(n-i))+(i<n?(i%2?-e[i]:e[i]):0n));const k=e.reduce((s,v,i)=>s+v*(bin(2*n-2,i)-bin(2*n-2,i-2)),0n);if(apex(a)!==k)throw Error([n,j]);cnt++;}
return cnt;})());
const S=[131,137,139,149,151,157,163,167,173,179,181,191,193,197];
const isPrime=n=>n>=2&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
if(Array.from({length:67},(_,i)=>131+i).filter(isPrime).join()!==S.join())throw Error("adjacency");
for(let q=0;q<=100;q++){
 let A=S.slice(1).map((x,i)=>(x-S[i])/2);A[6]=q;
 while(A.length>1)A=A.slice(1).map((v,i)=>Math.abs(v-A[i]));
 if(A[0]!==1)throw Error(q);
}
```
