# The exact saturation threshold for a marked origin

Weil's [twin-prime barrier](https://github.com/eliottcassidy2000/math/blob/028b76f47f0a7de9a046d45a4e9aba3e73274303/research/weil_gilbreath_parity_only_wall_certificate_would_imply_twin_primes_20261214.md) charges only parity. Here test the integer palette suggested by the [saturated sibling-distance atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-saturated-sibling-distance.md): a sibling of height s is colored min(s,K). Keep exact top gaps in the score. The colors come from the actual integer triangle, not an autonomous clipped approximation to it.

Fix a marked origin of height g and a target accepted at score ≥h>0. For K≥max(0,g−h+1), **every** path is accepted with clipped charges iff it is accepted with exact charges, and every accepted score is exact. The only nontrivial case is g≥h. Indeed on an accepted clipped path no edge can have true sibling cost exceeding K: one such edge already contributes K and leaves at most g−K≤h−1. Thus all charges on the accepted path were unmodified. Universally the bound is sharp: the two-site word (g,g) with g≥h has true apex 0, but on its first step clipping at K=g−h gives score h. For the threshold h=2, this localizes every false positive of cap K to origins with g≥K+2.

## Finite palette test on actual primes

For a prefix of the half-gap tape beginning at prime 3, compute the actual triangle A and a relaxed score triangle R. On top R=A. At each cell set

    R_child = max(R_left − color(A_right), R_right − color(A_left)).

This is exactly the maximum score over named paths for the chosen charges: append either last edge. The corresponding recurrence with full charges computes the true height, since max(a−b,b−a)=|a−b|. Since the color is a lower bound on actual toll, R is an upper bound on the actual wall. The index-zero cell at each depth is the desired prefix apex.

On the first 3,000 consecutive-prime half-gap prefixes, eight colors (0,1,…,6,≥7) suffice for **every** wall cell. Seven colors (cap 6) leave exactly 141 prefixes uncertified, the first ending at prime 20809, the last at 23539. The parity-only price leaves 2,988 uncertified. Here “uncertified” always means a valid relaxation is too weak, not a counterexample. The finite result does not imply any global cap, and the color computation itself uses the integer triangle.

```js
const N=3000,ps=[],sieve=new Uint8Array(50000);
for(let i=2;i*i<sieve.length;i++)if(!sieve[i])
 for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1;
for(let i=3;ps.length<=N;i+=2)if(!sieve[i])ps.push(i);
const top=Int16Array.from(ps.slice(1),(p,i)=>(p-ps[i])/2);
const answers=[];
for(let K=0;K<=7;K++){
 const A=top.slice(),R=top.slice();let count=0,first=0,last=0,max=0;
 for(let d=0;d<N;d++){
  const z=R[0];if(z<A[0]||A[0]>1)throw Error(["wall",K,d,z]);
  if(z>1){count++;if(!first)first=ps[d+1];last=ps[d+1];}
  max=Math.max(max,z);
  for(let j=0;j<N-1-d;j++){
   const a=A[j],b=A[j+1];
   R[j]=Math.max(R[j]-(K===0?b&1:Math.min(K,b)),R[j+1]-(K===0?a&1:Math.min(K,a)));
   A[j]=Math.abs(a-b);
  }
 }
 answers.push([K,count,first,last,max]);
}
if(answers.map(x=>x[1]).join()!=="2988,2855,2086,1054,486,278,141,0"
 ||answers[6].slice(2).join()!=="20809,23539,2")throw Error(answers);
console.log(answers);
```
