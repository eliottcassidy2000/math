# Exact fault distance for ternary addresses with mixed-precision Pell reads

The [parity-split prime-bank distance law](https://github.com/eliottcassidy2000/math/blob/cc148b06c0fa9e7694c9222bb4a01d1224260fb8/research/collatz-ternary-mark-exact-parity-split-bank-distance.md) extends without a search through higher-digit exponent pairs. What changes at prime powers is the **precision demanded of the common reflection center**, not the two-branch structure. Work in e≡1 mod 3, with target e mod 3^k, k≥2. Rows report a Pell square modulo p_i^A_i, p_i≥7, and may have weights. This is a verifier result, not a longer inverse-step exclusion.

## Construct the two small congruence problems

Let V=(5+2√6)², W=(73−28√6)/25, and let L be the lcm of the actual prime-power clocks ord_(p_i^A_i)(V). For each η∈{0,1}, choose a nonzero integer D_η with:
* v₃(D_η)=k−1;
* D_η odd if η=1 and divisible by the full 2-part of L if η=0 (always even);
* D_η divisible by the full prime-to-6 part of L.

For row i set a_i=min(A_i,v_(p_i)(V^D_η−1)). A row with a_i=A_i agrees automatically. Each remaining row can agree only if the **same** exponent sum S solves
```
V^S ≡ W mod p_i^(A_i−a_i).
```
This has no solution or one residue class modulo ord_(p_i^(A_i−a_i))(V). Keep that residue class only when compatible with S≡2 mod 3 and S≡η mod 2. Put an edge between two kept rows if their sum classes agree modulo the gcd of the two reduced moduli. Let K_η be maximum clique weight (maximum size for unweighted rows), and T_η the total weight of all nonautomatic rows, including rows with no retained class. The exact different-target distance is
```
min(T_0−K_0, T_1−K_1).
```
It gives the usual sharp criterion distance ≥2t+b+1 for t arbitrary wrong square reports and b flagged erasures.

## Proof

By the [prime-power factorization](https://github.com/eliottcassidy2000/math/blob/c3bf8fb04a4b1762c3d1be2b85820675654615a1/research/collatz-linked-prime-power-pell-fibers-reduced-clocks.md), equality at row i is equivalent to the valuation sum
```
v_(p_i)(V^(f−e)−1) + v_(p_i)(V^(e+f)−W) ≥ A_i.
```
For any admissible different-target pair, put D=f−e, S=f+e and η=D mod 2. Its difference has v₃(D)≤k−1. If ord_(p_i^j)(V) divides D for some j≤A_i, it divides D_η too: the latter retains every available divisibility at primes other than 3 (and only the odd part if η=1), and has the largest possible 3-valuation. Hence replacing D by D_η simultaneously increases every first valuation up to the relevant truncation. It leaves the admissible exponent sums unchanged, because D stays ≡0 mod 3 and preserves parity. Consequently there is an optimum at a canonical difference in each parity branch. Its surviving conditions on S are exactly the reduced congruences above. Pairwise CRT compatibility with each other and the fixed lane is sufficient; picking the maximum clique attains the claimed agreements at e=(S−D_η)/2 and f=(S+D_η)/2. Add a large common period if positive exponents are required.

At precision one, a nonautomatic row asks for the original reflection center and the reduced moduli are precisely the prime-field clocks, recovering the earlier theorem. At higher precision a row whose reflection fails to lift can still agree if the diagonal has already paid enough digits. Thus keeping only the full-precision reflection centers would miscount its contribution.