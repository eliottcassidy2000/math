# Small gaps and a growing prime wheel do not force the Gilbreath run estimates

This is a deterministic counterfeit, not a claim about the actual primes. It separates the three aims behind the [Chase–Hunter–Tao deterministic criterion](https://arxiv.org/html/2607.08712v1) and the archive's [folded endpoint moments](https://github.com/eliottcassidy2000/math/blob/7c6d5c1e631e431f38e0731d53ef53bc6057b98f/research/gilbreath_fair_eight_copy_control_and_folded_endpoint_moments_20261214.md).

## A prime-density tape with small gaps and growing local primality tests

There is an increasing odd integer sequence with all the following properties:

1. Its counting function is asymptotic to x/log x.
2. Every sufficiently late gap is O(log x), stronger than a Cramér-scale upper cap.
3. Eventually every term x is coprime to every prime ≤c log log x, for any fixed c<1/2.
4. In every fixed positive row r of its half-gap difference array, there are arbitrarily late blocks of length ≫X^(1/3) at numerical scales X where that row is constant odd and divisible by **all** odd wheel primes at that scale. The following row is zero over the block minus one cell. The same holds along a sequence of growing row depths.

Let q_k be the kth prime, W_k=∏_(p≤q_k)p, T_k=ceil(exp(W_k²)). Ignore finitely many initial stages. In stage [T_k,T_(k+1)) take only integers congruent to 1 mod W_k. Start at the smallest such integer in the stage. Let L_k=floor(T_k^(1/3)) and r_k=1+v₂(k). First take L_k+r_k+2 consecutive *chosen* gaps (not gaps between consecutive primes) of lengths

    W_k (1 + b_j),     b_j = binom(j,r_k) mod 2.

This occupies O(W_k T_k^(1/3)) of the stage. Fill the rest of the stage, while remaining below the next threshold, by taking each next gap to be the least multiple of W_k that is at least log x for the current point x. Restart at the first 1 mod W_(k+1) at or above the threshold.

Within stage k, W_k≤sqrt(log x), so the ordinary filling gaps are log x+O(sqrt(log x)); engineered gaps are at most 2W_k. A transition costs at most the next prospective ordinary gap plus W_(k+1), which is O(log T_(k+1)). By the PNT, log W_(k+1)= (1+o(1))q_(k+1) and q_(k+1)/q_k→1. For x<T_(k+1), log log x≤2 log W_(k+1)+o(1), so c log log x≤q_k eventually for any fixed c<1/2. All the asserted local sieving holds.

To see prime density, integrate dt/log t along filling gaps; each carries 1+o(1), uniformly on the tail. A patch begins at T_k+O(W_k), has O(T_k^(1/3)) chosen points and contributes at most O(W_k T_k^(1/3)/log T_k) to the integral. With T_(k+1)≥T_k², the sum of these discrepancies, also including a partially seen patch and the negligible stage crossings, is o(x/log x). This uses the PNT as a standard fact about primorial size, not as a claim that these chosen integers are prime.

## Exactly what the integer and parity colors see

Let D denote adjacent absolute difference. On a binary row, D is the forward Pascal difference Δ=1+S in F₂. Pascal's rule gives Δ^r binom(j,r)=1. Within the engineered patch the normalized top half-gap is (W_k/2)(1+b_j). Adding the constant 1 to all entries vanishes after one difference, and the positive factor W_k/2 commutes with all absolute differences. Thus row r_k has constant value W_k/2 throughout the supported patch, and row r_k+1 has zeros. The factor is odd and is divisible by every odd prime ≤q_k. Every fixed positive r appears at infinitely many k, and r_k also grows on a subsequence; L_k dominates r_k. This proves the claimed run lengths. For row zero a constant subpatch would also be possible without changing the bounds.

The odd multiplication-table mechanism is precise: W_k/2 is a unit mod 2 and annihilates the entire signal in the odd wheel's residue coordinates. A composite ambient modulus retains the CRT distinction between these coordinates; quotienting just to the unit side forgets the annihilator. This is not the same as an odd Collatz branch. For any odd m dividing W_k/2, the accelerated odd maps (3x+1)/2 and (3x−1)/2 send x≡0 mod m to the opposite *units* ±2^−1, whereas every absolute-difference row stays zero mod m once all its inputs do. The translation, not the multiplier 3, makes the two transports different. Negation conjugates the two signed affine branches but preserves the ideal that absolute differences cannot leave. Compare [the archived 3x−1 cycle synthesis](https://github.com/eliottcassidy2000/math/blob/c0c3467067b7ac167516b41a3202939aef2f07b3/05-knowledge/results/collatz_procgen_20260922_synthesis.md) and [the square-tail all-wheel model](https://github.com/eliottcassidy2000/math/blob/c7f94757721ca6c9eab182649994db79dc93187d/research/weil_gilbreath_admissible_persistent_low_orange_square_tail_20261214.md).

This separates a numerical gap cap, density, and even a growing small-prime wheel from the two uniform run estimates. It leaves open exactly what must use actual consecutiveness: prove uniform parity or folded odd-divisibility witnesses in the true prime tape rather than infer them from its cap or small-prime sifting.

## Short exact check of the programmed rows

```js
for(let r=1;r<=60;r++){
  // Direct Lucas submask criterion for binom(j,r) mod 2.
  let a=Array.from({length:192},(_,j)=>105*(1+Number((j&r)===r)));
  for(let t=0;t<r;t++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
  if(a.some(x=>x!==105))throw Error(r);
}
```
