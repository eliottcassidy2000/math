# Modulo 3, a nonzero shallow Gilbreath run has a four-state clock

Let P_i be a consecutive block of odd primes all greater than q, let G_i=(P_(i+1)−P_i)/2, and set B_i=|G_(i+1)−G_i|. A run divisible by q in the **second absolute-difference row of the half-gaps** means a constant residue B_i≡r mod q on a block one entry longer. Keep the real signs σ_i=sign(G_(i+1)−G_i), which were lost on taking B. For odd prime q and r≠0 the normalized state

    X_i=P_i/(2r) mod q,       Y_i=G_i/r mod q

obeys (X,Y)→(X+Y,Y+σ). Illegal states have X=0 or X+Y=0, since the associated base pair includes a multiple of q. This gives an exact modular first-hit test, not a test for primality outside q.

## The four-state clock

At q=3 the legal states are A=(1,1), B=(2,2), C=(1,0), D=(2,0). The complete internal arrows are

    A --+--> B,     A --−--> D --−--> B,
    B --−--> A,     B --+--> C --+--> A.

Thus between A and B the clock alternates between a choice of one sign and a choice of two opposite signs. In one direction the alternatives are `+` and `--`; in the other they are `-` and `++`. Starting or ending inside a detour introduces only a boundary fragment. The two choices are prefix-disjoint at either endpoint, so tilings of n sign steps starting at A and ending at either A or B count exactly F_(n+1): the choices of lengths 1 and 2 are in bijection with compositions into those parts. This is an entropy statement for the modular language, not a count of prime blocks. In particular the modulus alone cannot force a first hit in bounded time. If r=0, the half-gaps are instead constant mod 3, and a block of at least three primes forces that constant to be zero.

A separate diagnostic works for any odd q and a sign word continued with period m. At phase j let S=Σσ on the period, A_q=rS, and H_j=Σ G over the first full period from phase j, all mod q. The successive prime residues at that phase are

    P_(j+km) = P_j + 2 H_j k + m A_q k(k−1) (mod q).

Indeed one period increments every half-gap by A_q, so the period's total gap increments by 2mA_q. If mA_q≠0, unlimited modular survival on that phase is equivalent to the quadratic discriminant (2H_j−mA_q)²−4mA_q P_j being a nonsquare, with zero counted as a square. If mA_q=0, it is equivalent to H_j=0 and P_j≠0. Inspect every phase, not just one. Any obstruction at a phase hits within q visits of that phase. Thus the phase test distinguishes an actual first zero from the eventual drift type. At q=3 the alternating period-two signs have S=0, so a long block of that form requires G_i+G_(i+1)=0 mod 3, rather than requiring both individual gaps to be zero.

## Consecutive-prime replay through 20 million

Among primes from 5 through 20,000,000, the longest constant **nonzero** mod-3 B block has length 20, giving 19 divisible cells one difference row later. A first witness starts at 3,813,773, ends at 3,814,127, and has half-gaps

    19,18,11,1,11,10,14,4,5,12,13,12,5,9,10,3,2,1,14,1,2.

Its B residue is 1; its next row is

    6,3,0,9,3,6,9,6,6,0,6,3,3,6,6,0,12,0,12.

This is **not** a positive-only run. Restricting to a sign period of two (including period one) drops the maximum B length to 13, first reached at 780,823. In the unrestricted witness the two-rail alternating sign hypothesis is false, even though the four-state clock still captures all residues.

```js
const N=20_000_000, sieve=new Uint8Array(N+1), p=[];
for(let i=2;i*i<=N;i++) if(!sieve[i])
  for(let j=i*i;j<=N;j+=i) sieve[j]=1;
for(let i=5;i<=N;i+=2) if(!sieve[i]) p.push(i);
const diff=i=>(p[i+2]-2*p[i+1]+p[i])/2;
for (const period of [0,2]) {
  let len=0,last=0,best=0,start=0;
  for(let i=0;i+2<p.length;i++) {
    const r=Math.abs(diff(i))%3;
    if (!r) len=0;
    else if (!len || r!==last) len=1;
    else if (period && len>=period &&
             Math.sign(diff(i))!==Math.sign(diff(i-period))) len=period;
    else len++;
    last=r;
    if(len>best){best=len;start=i-len+1;}
  }
  console.log(period,best,p[start],p[start+best+1]);
}
```

This combines three differently scoped mechanisms: the [residual first-passage clock](https://github.com/eliottcassidy2000/math/blob/00a7a1f1eabeb8df74b460ff9719223df0121871/research/heraclitus-project03-marked-spine-exact-residual-first-passage.md) motivates testing the first exit of a retained state rather than a late read; the [Collatz endpoint-budget law](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) keeps the additive register separate from the stopping constraint; and [the actual-prime endpoint construction](https://github.com/eliottcassidy2000/math/commit/6869c14b79e4bd1aaa0f14dbcb82ef2654ee2d26) distinguishes a modularly legal word from a certified consecutive-prime block. Neither the finite record nor the Fibonacci count yields a uniform upper bound on actual runs, leading-edge Gilbreath, or a Cramér bound.
