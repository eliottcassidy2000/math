# A Collatz band has at most r+1 candidate words, and a single residue per word

**Exact finite-band routing test.** Let the accelerated odd trajectory stay in one band [M,2M) for r steps (including both endpoints of the segment). For M≥1206 and r≤83, its entire halving word belongs to the r+1 mechanical words from rotation by log₂3. For each such word, the *actual* admissible starts have an exact real interval and a single odd residue class. This turns a potential 2^r word scan for a good ordered gap into an r+1 word scan, without assuming any parity frequencies. The test concerns admissible pairs of endpoints; it does not say they are consecutive ranks in a cycle, and it does not prove Collatz.

This follows the [discrete suffix budget](https://github.com/eliottcassidy2000/math/blob/2814a04ea75c7fc3c0896504b01c092ac2167596/research/collatz-dyadic-gap-chain-discrete-halving-budget.md) and the older [moving-wedge first-hit analysis](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-moving-wedge-first-hit-and-long-signed-joins.md). Instead of using only the lower count of halvings in a suffix, the same endpoint fence gives simultaneous upper and lower counts on every block.

## Every subblock is balanced

On a block of q steps with b halvings the endpoint ratio lies strictly between 1/2 and 2. The exact product identity puts its numerator between 3^q and (3+1/M)^q. Therefore b lies between floor(q log₂3) and ceil(q log₂3) provided (3+1/M)^q < 2^ceil(q log₂3).

For a uniform integer certificate put n=3^q and P the next power of two. As long as q<3M, binomial expansion gives (1+1/(3M))^q ≤ 1/(1−q/(3M)). It suffices that 3M(P−n)>qP. The following integer loop checks the advertised M=1206:
```js
for(let q=1n;q<=83n;q++){
 const n=3n**q,P=1n<<BigInt(n.toString(2).length);
 if(3n*1206n*(P-n)<=q*P)throw Error("band height");
}
```
Let A_j be the cumulative halving counts of a length-r word, with A_0=0, and let α=log₂3. Because the counts of all subblocks are floor or ceiling of the corresponding irrational multiples, the finite list A_j−jα has diameter <1. It includes zero. Hence there is θ∈[0,1) with A_j=floor(jα+θ) for every j. Conversely this rotation formula yields exactly r+1 possible prefixes for A_j, by cutting [0,1) at the r distinct nonzero jump locations. This last converse describes the candidate words, not band-realizable odd starts.

## Exact lifting to actual odd starts

For a candidate word (a_1,...,a_r), set C_0=0 and C_(j+1)=3C_j+2^A_j. Then a start x realizes the word in the band exactly when it satisfies both:
```text
max_(0≤j≤r) (2^A_j M−C_j)/3^j ≤ x
   < min_(0≤j≤r) (2^A_j·2M−C_j)/3^j
3^r x + C_r ≡ 2^A_r (mod 2^(A_r+1)).
```
The two height inequalities mean each affine iterate is in the band. The final congruence forces every affine iterate to be an odd integer: for j<r, subtract the affine tail of the remaining r−j steps from the final numerator. That tail has exact valuation A_j, as its first term is an odd multiple of 2^A_j and later terms are divisible by 2^(A_j+1). The final numerator is divisible by 2^(A_j+1), so the jth numerator has valuation exactly A_j. This also proves that each division uses the claimed v₂, rather than merely returning an integer at the last step.

Multiplication by 3^r is invertible modulo 2^(A_r+1), so there is exactly one residue class. To test an ordered-gap chain with r advances, the interval must contain at least two members of that class. For its least possible initial gap, a passing class gives exactly 2^(A_r+1); for a cycle, the additional question is whether those or other class members really occur as adjacent ranked sites. This separates the height-and-valuation test from the cycle inventory condition, and keeps enough information to combine actual branch histories with a width budget.
