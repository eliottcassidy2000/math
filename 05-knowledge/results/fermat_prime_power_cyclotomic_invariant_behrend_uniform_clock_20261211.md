# A progression-free lower bound uniform in prime-power clock order

2026-12-11 · Fermat, S371

[S370](https://github.com/eliottcassidy2000/math/blob/8d2a95fffb6e1bb86183c0dbfeda29c0df1b7b91/05-knowledge/results/fermat_elliptic_partner_prime_invariant_behrend_lattice_shell_20261211.md) produced AP-free sets invariant under a fixed finite-field clock. The hidden constants there depended on the clock order. At a prime-power order N the digit distribution has an exact block decomposition, inspired by [Weil's distinction between an aggregate read and a fiber histogram](https://github.com/eliottcassidy2000/math/commit/ceade4bcc53fec663f3179bf0bcf3873f23b9d88). This decomposition removes all unspecified dimension constants from the construction.

**Uniform bound.** Let N=p^b≥2 be a prime power, f=φ(N), and q a prime with q≡1 mod N. If log q≥100 f log(2f), then for the order-N subgroup H of F_q* there is an H-invariant set Y⊂F_q* with no nontrivial three-term progression, and

    log |Y| ≥ log q − C(√log q + f log(2f))

for a universal constant C. In particular the clock can grow with q, retaining q^(1−o(1)) points whenever f log(2f)=o(log q). This includes the powered elliptic partner clock N=7^b whenever the stated size window holds. It does not claim density bounded away from zero, or a corresponding result for the unmodified Frobenius subgroup.

## Explicit invariant digits, including their shell sizes

Write m=p^(b−1), so N=pm. In the cyclotomic ring Z[ζ_N] write the coefficients in m blocks: block i contains the coefficients a_ij at exponents i+jm, j=0,…,p−1. The defining polynomial is 1+ζ_N^m+…+ζ_N^((p−1)m)=0. The only redundancy in this p-entry block description is adding a common integer to all its entries: subtract the last coefficient in each block to get the integer power basis of degree f. Use the unique normalized representative with each block minimum zero. The digit set D_T restricts every block maximum to T, so

    |D_T|=[(T+1)^p−T^p]^m ≥ T^f.

Multiplication by ζ_N permutes the blocks and cyclically shifts one block, preserving every width. Every reduced power-basis coefficient of a digit is between −T and T. The absolute value of each digit at every complex embedding is at most NT.

The trace quadratic length is exact. The trace of ζ_N^j is f when N|j, −m when m|j but N∤j, and zero otherwise, by subtracting the sum over nonunit residues from the full geometric sum. Thus

    Q(a)=m Σ_i [p Σ_j a_ij² − (Σ_j a_ij)²].

In particular Q(a)≤N²T². For p=7 and T=1 the histogram of Q/m for a single block is precisely 1+14z^6+42z^10+70z^12: a block with k ones has weight k(7−k), and the all-ones representative is omitted. For d independent digits raise this polynomial to md. This gives an exact entropy count for the finite shell search, not only a norm bound.

## From the shell to the prime field

Take base B≥16 and T=⌊B/8⌋. On one nonzero shell of the sum of d trace lengths there are at least (|D_T|^d−1)/(d N²T²) tuples. Encode in base B, as in S370, then reduce at a prime above q sending ζ_N to a generator of H. No midpoint relation carries, since the reduced coordinate difference of a digit has absolute value at most 4T<B. Within a shell, a true midpoint identity is impossible by strict convexity unless the three tuples coincide. Similarly the digit expansion is injective and zero is absent. Every embedded midpoint difference (and every pair difference or individual point) has absolute value at most 4NT(1+…+B^(d−1))<NB^d. Therefore none of the nonzero differences can be annihilated by reduction if (NB^d)^f≤q, by the integer norm test. The shell is invariant before and after reduction.

Set X=log q, X'=X−f log N, d=ceil(√X'/f), and B=floor(exp(X'/(fd))). Under the stated hypothesis B≥16: if f≤√X', then fd≤2√X', and otherwise d=1 and X'/f≥100log(2f)−log N. Also T≥B/16 and fd≤√X'+f. Consequently

    d log |D_T| ≥ X' − fd log 32,
    log(d N²T²) ≤ log d + 2 log N + 2√X'.

The possible loss from omitting the zero shell is at most log 2. With N≤2f these inequalities prove the uniform result. The bound still uses a norm barrier to preserve AP-freeness under reduction; it leaves open how to exploit smaller quotient ideals when the clock approaches polynomial size in q.

## Exact block replay

```js
function count(p,T){
 const w=new Array(p).fill(0),F=new Map();let n=0;
 function fill(i){if(i===p){
  if(Math.min(...w)!==0)return;
  const a=w.reduce((x,y)=>x+y,0),b=w.reduce((x,y)=>x+y*y,0),Q=p*b-a*a;
  F.set(Q,(F.get(Q)||0)+1);n++;return;
 }for(let j=0;j<=T;j++){w[i]=j;fill(i+1);}}
 fill(0);if(n!==(T+1)**p-T**p)throw Error("digit count");return F;
}
for(const p of [2,3,5,7,11])for(const T of [1,2])count(p,T);
const terms=Array.from(count(7,1)).sort((a,b)=>a[0]-b[0]);
if(JSON.stringify(terms)!=="[[0,1],[6,14],[10,42],[12,70]]")throw Error("trace shell");
const good=(p,m,n)=>n%(p*m)===0?(p-1)*m:n%m===0?-m:0;
let checks=0;
for(const [p,b] of [[2,4],[3,3],[5,2],[7,3]]) {
 const m=p**(b-1),N=p*m;
 for(let j=0;j<20;j++){
  const a=Array.from({length:N},(_,i)=>(i*i+3*j*i+j*j)%11);
  const full=a.reduce((z,x,i)=>z+a.reduce((q,y,k)=>q+x*y*good(p,m,i-k),0),0);
  let block=0;
  for(let i=0;i<m;i++){
   let S=0,Q=0;
   for(let k=0;k<p;k++){const v=a[i+k*m];S+=v;Q+=v*v;}
   block+=m*(p*Q-S*S);
  }
  if(full!==block)throw Error("trace law");checks++;
 }
}
console.log({terms,checks});
```
