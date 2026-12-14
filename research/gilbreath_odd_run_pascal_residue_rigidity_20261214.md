# A long odd Gilbreath strip forces a periodic prime-residue word

The [window Lucas profile dictionary](https://github.com/eliottcassidy2000/math/blob/0767c4bbfaff43db07215514395607a6fcae5d2b/research/gilbreath_arbitrary_window_lucas_profile_dictionary_20261214.md) groups sign transport by binary addresses. Here the same address structure is used upstream, on actual prime residue labels. No model for the signs or distribution of prime residues is assumed.

Take consecutive odd primes p_i and their half-gaps g_i=(p_(i+1)−p_i)/2. Write D for adjacent absolute difference, Δ for the forward XOR difference, and b_i=(p_i−1)/2 mod 2, the binary label distinguishing the two prime classes mod 4. Then D^t g mod 2 = Δ^(t+1)b. The half-gap normalization is essential: all unnormalized interior gaps are already even.

Suppose a length-L interval of D^t g is entirely odd. Put r=t+1≥1 and let P=2^s be the smallest power of two strictly larger than r. The L+r prime labels over that interval agree with a periodic binary word of **exact period P**. In every full P-label block, each residue class mod 4 occupies at least

    P / 2^popcount(r)

places, and there are at least P / 2^popcount(r−1) switches when the block is counted cyclically. In particular a long odd strip cannot be fed by an arbitrarily one-sided prime residue sequence at fixed depth. The two bounds, and their counterparts for every smaller XOR difference, are simultaneously sharp in the binary model. No assertion is made that the extremizers are attained by consecutive primes.

## Proof and equality classification

At a local origin the unique solution of Δ^r b=1 with prescribed first r bits is the binary Newton expansion

    b_i = Σ_(0≤j≤r) c_j binom(i,j) mod 2,    c_r=1.

This follows from Pascal's identity and recurrence uniqueness (the last input has coefficient one), including on a finite window. Lucas's parity rule turns binom(i,j) into a monomial in the s binary digits of i: the variables used are exactly the set bits of j. Hence the extension is P-periodic. A shift by P/2 equals adding Δ^(P/2), because in characteristic two (1+Δ)^(P/2)=1+Δ^(P/2). Since r≥P/2, this shift changes the word. A smaller period would divide P after taking the gcd of periods, so the least period is exactly P.

Let R be the occupied bits of r. Fix the other bits of the address. XOR over the R bits gives 1: the only monomial divisible by the R monomial is its own, since any strict superset has index >r. Thus each of the P/2^|R| coordinate fibers contains an odd number of 1s. Applying the same argument to b+1 shows each fiber also contains an odd number of 0s. Taking b_i=binom(i,r) attains the bound for 1s, and its complement attains it for 0s. For Δ^a b, 0≤a<r, Pascal gives the same proof with highest index r−a. The monomial tape attains all the corresponding lower bounds on 1s at once. Cyclic switches of b are 1s of Δb; when r=1 that derivative is identically 1, in agreement with the switch formula.

**Exact extremizers.** With a specified minority label (say 1), equality holds iff the 1s are the graph of one bit-valued function f_j for each j in R, where f_j can use *only* unoccupied bits with indices <j. Necessity: equality puts exactly one 1 in each fiber, so its indicator is the product over j in R of (x_j+1+f_j). The coefficient at monomials using all R bits except j comes exactly from the factor 1+f_j, with no cancellation from other factors. A free bit above j in one of those monomials would give an index >r. Sufficiency: on expanding the product, the largest omitted R bit is higher than every free bit contributed by the omitted factors, so all replacement terms have index <r. Therefore for a specified minority label the number of extremizers in one period is exactly

    2^(Σ_(j in R) 2^#{i<j : i not in R}).

At r=27 (half-gap depth 26), P=32, each class must appear at least twice, there are at least four cyclic switches, and there are exactly 64 words minimizing the count of a specified label. At r=127 (depth 126), P=128 and the minority count can be one; there are exactly 128 singleton words for a specified label. Different r can therefore impose very different distributional requirements even on long strips of the same color.

## What this does and does not rule out

It is an unconditional necessary condition for an odd run of actual normalized gaps. It also gives the exact finite prime-pattern question left over: have the real consecutive-prime mod-4 labels repeated one of these Newton words for the proposed length? It does not bound that repetition. By contrast no location-independent ceiling on even runs (or runs of divisibility by a fixed odd prime) is possible, even at fixed depth. [Shiu's congruent-prime strings theorem](https://doi.org/10.1112/S0024610799007863), applied modulo 4 times the desired odd modulus, supplies arbitrarily many consecutive primes with all normalized gaps divisible by both. Divisibility persists down the difference triangle. Any useful upper bound on such runs must allow growth with location, or impose additional conditioning.

## Finite replay

```js
const pc=x=>x===0?0:1+pc(x&(x-1));
for(let r=1;r<16;r++){
 let P=1;while(P<=r)P*=2;
 const min=P>>pc(r),minSwitch=P>>pc(r-1),s=Math.log2(P);
 let e=0;for(let j=0;j<s;j++)if(r>>j&1)e+=1<<(j-pc(r&((1<<j)-1)));
 let a=P,b=P,n=0;
 for(let c=0;c<(1<<r);c++){
  const w=Array.from({length:P},(_,i)=>{
   let bit=+( (i&r)===r );
   for(let j=0;j<r;j++)if((c>>j&1)&&((i&j)===j))bit^=1;
   return bit;
  });
  const weight=w.reduce((z,x)=>z+x,0);
  const sw=w.filter((x,i)=>x!==w[(i+1)%P]).length;
  a=Math.min(a,weight);b=Math.min(b,sw);n+=+(weight===min);
 }
 if(a!==min||b!==minSwitch||n!==2**e)throw Error("rank "+r);
}
```
