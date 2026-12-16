# A prime-residue price for the hidden Gilbreath switches

The [two-layer hidden-switch cube](https://github.com/eliottcassidy2000/math/blob/8f3271477172fb130b48d677656ccb98f467cf72/research/gilbreath-two-layer-overlap-independent-swap-cube.md) and its [fault-optimal adaptive readout](https://github.com/eliottcassidy2000/math/blob/5d1a669a447f866ee5eb114ab5ddb02654f6390b/research/gilbreath-two-layer-swap-cube-adaptive-fault-optimum.md) are synthetic. Here is an unconditional obstruction to turning **those very tapes** into consecutive-prime windows by a single odd multiplier. We also give the exact local-admissibility criterion and a conditional realization after paying it. This is not a bound on arbitrary prime windows or on the prime-2 wall.

Write M=2^(k−2)−2 for the number of switches, and let L be an odd multiplier of all half-gaps (raw differences are then twice the scaled tape). For depth 61, M=14:

* Every fixed switch word needs L at least **3,457,939,485** even to clear the local residue obstructions. The individual least multipliers range up to 3,710,369,067,405.
* If one wants a single common permissible starting residue at each prime, valid for every switch word, the least multiplier is **307,444,891,294,245,705**, the product of all odd primes through 47.

As M grows, the second minimum has logarithm (28/9+o(1))M. The logarithm of the first minimum is at least (91/45−o(1))M, uniformly in the switch word.

## Prefix addresses make the obstruction exact

Each repeated switch block has half-gap word (2,3,1,1) or (3,2,1,1); both advance the cumulative address by 7. There are three initial and three terminal unit gaps. For b_j∈{0,1}, write the normalized prefix addresses as
```
0,1,2;
7j + {3,5+b_j,8,9}   (0≤j<M);
7M+{3,4,5,6}.
```
Every switch word contains the three fixed tracks with starts 3,8,9; their union over words uses starts 3,5,6,8,9. The seven listed initial/terminal points are common. This also shows exactly why substituting a modular obstruction on one randomly sampled switch word does not price a shared residue condition for the whole family.

For any set S of these addresses and odd prime p∤L, multiplication by 2L is a permutation mod p. A start n can avoid a multiple of p throughout n+2LS iff S does not fill the residues mod p. If p divides L, choose any unit start. At 2 take an odd start. Thus the least admissible L is precisely the product of the odd primes covered by the address set, either for one word or for the union, according to the requirement. Only p≤|S| need be checked; CRT gives simultaneous allowed starts for them, and larger primes cannot be filled. The conclusion is necessary for actual prime windows whose start exceeds the obstructing primes. It does not yet give simultaneous primality of the chosen terms.

## Growth of the exact common minimum

For p>9 and p≠7 multiply the tracks by 7^−1 mod p, so each becomes an interval of M consecutive residues on the p-cycle. If p≡a mod7, the start from an offset x is (x+k_x p)/7, where k_x≡−x a^−1 mod7 in {0,…,6}. The largest spacing of the interval starts is therefore γ_a p/7+O(1), where γ is the largest cyclic step among the corresponding k_x. The O(1) is uniform because the offsets x are fixed. With the initial/terminal residues included, a spacing at most M is sufficient for coverage, and a spacing exceeding M+7 is impossible to cover. Thus only O(1) primes per residue class near 7M/γ_a can have ambiguous boundary membership.

For classes a=1,2,3,4,5,6, γ is (2,2,3,3,2,2) for the union. It is (5,3,3,3,3,5) for the fixed three tracks. The [fixed-modulus prime number theorem in progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2) sums log p in each class up to the indicated cutoff as one sixth of that cutoff plus o(M). Thus the common logarithmic cost is 28M/9+o(M), and the fixed three tracks alone give 91M/45−o(M) for every word. Finitely many small primes and the O(1) boundary exceptions per class do not change these constants.

**Cramér comparison, conditional only.** Each word includes a raw gap 6L. In a hypothetical realization inside [X,2X] with all its starts above the obstructing primes, a Cramér-scale uniform upper bound on consecutive gaps would consequently give M≤(90/91+o(1))log log X, for a single scaled switch word. If L must clear the common-residue constraint the analogous coefficient is 9/14. This does not bound M for other hiding mechanisms.

## What admissibility does buy, conditionally

Fix an admissible scaled word with offsets 2LS. Under the [prime k-tuples conjecture for admissible linear forms](https://doi.org/10.1112/S0010437X16007296), every such fixed word can occur on infinitely many consecutive-prime windows. To force consecutiveness rather than just prime hits, assign each omitted offset in the finite span a different auxiliary prime larger than the span. Choose the start by CRT to make each omitted offset divisible by its assigned prime, and choose the start odd. None of these primes divides a selected term on this progression, since the differences of offsets are less than each chosen prime. The retained affine forms are admissible: for the primes dividing the progression step use the constructed unit residues, and at all other primes multiplication by the step is invertible and the original tuple was admissible. Dickson then supplies all selected primes; for sufficiently large starts all omitted terms are composite. This uses an unproved input. Scaling by the same odd L keeps the two supplied records identical across the switch family after rescaling and preserves the apex parity, but nothing here puts any such word at the start of the prime sequence.

Archive transfers: [address rather than marginal parity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-all-proper-driver-marginals-parity-trade.md), [same-address CRT blindness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-parity-in-crt-blind-trades.md), and the [actual prime short-cluster construction](https://github.com/eliottcassidy2000/math/blob/33b398c93bff38bfb6b9bed6ff975c76c696e580/research/weil-gilbreath-growing-modulus-short-cluster-zero-runs.md) distinguish retained marks, common congruences and realized consecutive sequences.

```js

function offsets(M,v=null){
 const S=[0,1,2];
 for(let j=0;j<M;j++){
  const middle=v===null?[5,6]:[5+((v>>j)&1)];
  S.push(...[3,...middle,8,9].map(t=>7*j+t));
 }
 for(let t=3;t<=6;t++)S.push(7*M+t);
 return S;
}
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
function minScale(S){
 let z=1n;
 for(let p=3;p<=S.length;p+=2)
  if(prime(p)&&new Set(S.map(s=>s%p)).size===p)z*=BigInt(p);
 return z;
}
const M=14;
if(minScale(offsets(M))!==307444891294245705n)throw Error("common");
let lo=null,hi=0n,count=0;
for(let v=0;v<1<<M;v++){
 const z=minScale(offsets(M,v));if(lo===null||z<lo){lo=z;count=0;}
 if(z===lo)count++;if(z>hi)hi=z;
}
if(lo!==3457939485n||hi!==3710369067405n||count!==10992)throw Error("individual");
```
