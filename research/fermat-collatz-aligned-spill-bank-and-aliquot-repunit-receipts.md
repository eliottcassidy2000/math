# Aligned twenty-step spills and aliquot repunit receipts

## What is transferred

The [lateral Collatz compiler](https://github.com/eliottcassidy2000/math/blob/7e9e85f46b8f4c0056aa4efadc6f99c023496654/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md) combines an ordered forward word with an exact inverse, then checks source height on that same guarded class. The [aliquot 220/820 study](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/aliquot_220_820_log_zeta_twelve_clock_20261209.md) already shows why an equal divisor sum is not a return: the candidate can miss the actual successor. Transfer the compiler structure, not the stopping proof, and keep guard, carry, and exact landing separate.

## The aliquot inverse bank is an exact repunit bank

For s(n)=sigma(n)−n, odd prime p, and a≥1, let R_a=2^a−1. Then
`s(2^a p)−1=R_a(p+2)`.
At an even target z, the entire predecessor family of this shape consists of
`n_a=2^a((z−1)/R_a−2)`,
exactly when R_a divides z−1 and the expression inside the parentheses is an odd prime. Necessarily R_a≤(z−1)/5. At a fixed z the quantity `n_a=(1+1/R_a)(z−1)−2^(a+1)` strictly decreases with a, so checking strict smaller-source order needs no search once the two prime guards pass. Unlike a Collatz parity cylinder, neither guard can be inferred just from the overlap congruence. With g=gcd(a,b), Euclid on the exponents gives gcd(R_a,R_b)=R_g. Thus an a-chart joins a b-chart only when `R_b/R_g | p+2`, and then the remaining guard is the exact primality of `(R_a/R_g)(p+2)/(R_b/R_g)−2`.

The old 20→22←38 example is the a=2 and a=1 pair. The first even target with at least two of these parents is 16 (12,26); with at least three it is 64 (56,76,122). The first with at least four is already five-way: for 316, the entire bank is
`192,304,344,412,626 → 316`
with exponents 6,4,3,2,1 respectively. The first with at least six through 2,000,000 is 1,689,346. A sieve replay is appended. These are counts in the restricted shape, not all aliquot parents.

For any finite exponent set A put L=lcm(R_a:a in A). Then z=Lt+1 and `p_a=(L/R_a)t−2` name a simultaneous bank. The prime forms have no fixed prime obstruction: at odd ell choose t≡0; at 2 choose t odd, since L/R_a is odd. Dickson's simultaneous prime-value conjecture would give arbitrary bank width. The local check is unconditional; the unbounded prime-value conclusion is not.

## A sign phase, not a shared orbit

The [signed square hinge](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/marked_24_fork_aliquot_and_signed_hinge_20261207/README.md) has −1,5,−7 above the arithmetic progression of squares 1,25,49, with two different signed displacements. The triple is not a single Collatz orbit. The [mod-nine companion](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/mod9_vortex_solfeggio_marked_carry_20261208/README.md) finds its order-three residue orbit 8→5→2→8. This same ordered phase is read off the aliquot bank as `R_a+1=2^a (mod 9)` for a=3,5,7 mod 6: advancing a by two multiplies by 4. It reads an exponent, not a primality guard. In the Collatz growing 110 blocks the shifted height h=x+5 is multiplied by 9/8. Raw h becomes 0 mod 9 after one block, whereas the *scaled* read h_i/9^i is multiplied by 8^(-1)=−1 mod 9 (the read is integral throughout the k-block cylinder). That is a two-clock, not the old three-clock.

The [old 8/9 square-sum port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) keeps each endpoint named; a product clock alone does not give Hamiltonian gluing. The exact transfer below replaces the product clock by the ordered pair of widths 9 and 8 and keeps both incoming parity words, instead of reasoning merely from the appearance of those integers.

## Twenty-step uniform receipts on the two aligned 110 arms

Use shortcut T and positive signed table address 4u+1 for the plus rail in this section, matching the [mod-19 seam note](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md). For k≥1 and m≡1 mod 8 positive, let starting seeds be `8^k m−5` and `2·8^k m−5`. Both run 110 exactly k times as an initial block prefix (the next block need not be 110). At the marked exit they are x=9^k m−5 and 2x+5. Put x≡4 mod 8 on the dyadic chart. Allow both tail clocks up to 20. For each residue x mod 2^19 the words on the small arm through 19 and the big one through 20 are fixed. An equality on the entire lifted class requires identical slopes in x; unique factorization forces the big arm to take one more step and to have the same odd count. Once the slope matches, comparing one actual pair determines exact affine equality. Keep only the first such time. Earlier accidental intersections at some isolated lifts are not counted by this definition.

The counts by smaller clock t=5,…,19 are:
`16384,8192,4096,2048,1024,512,512,512,448,416,368,320,284,254,232`.
All 35,602 of the 65,536 classes hit with different last edge parity, hence have fresh tails at the marked equality. Because multiplication by 9^k permutes dyadic residues, this is the same slice 17801/32768 at each k. Also the mod-19 seam is present at the aligned boundaries iff 19 divides m: the table address is 4·9^i·8^(k−i)m−19, and the larger table is twice that plus 19. CRT gives *the same fraction*, conditioned separately on seam present or absent. The equal-entry layers cannot improve this exact certificate count. This is a small structured bank, not a change to the earlier 99.19% compiler density.

The first rule is transparent: x=32u+4 yields words 00101 and 100100, and both tails land at 9u+2. For k≥17 this point is above both original seeds and neither orbit has dropped by its own time of joining. The smallest post-exit value on the small arm is 6u+1 (u≥1) and on the big arm it is 9u+2; substitution `32u+9=9^k m` proves the inequalities. Both conditions on m (x≡4 mod 32, and seam present or absent) occur in infinite progressions. Named branches previously differ; the equality is not inferred from a table overlap. At fixed k there can be isolated earlier coincidences with different slopes; the chart counts no such coincidences as uniform receipts.

## Replay

```python
def T(x): return (3*x+1)//2 if x%2 else x//2
from collections import Counter
clock=Counter()
for x in range(4,2**19,8):
    a,b=x,T(2*x+5)
    na,nb=0,1
    la,lb=-1,1
    for t in range(20):
        if na==nb and a==b:
            assert la!=lb
            clock[t]+=1
            break
        la,lb=a%2,b%2
        na+=la; nb+=lb
        a,b=T(a),T(b)
assert [clock[t] for t in range(5,20)]==[16384,8192,4096,2048,1024,512,512,512,448,416,368,320,284,254,232]
assert sum(clock.values())==35602

N=2_000_000
prime=bytearray(b'\x01')*(N+1); prime[0:2]=b'\x00\x00'
for p in range(2,1+int(N**0.5)):
    if prime[p]:
        prime[p*p::p]=bytes((N-p*p)//p+1)
first={}
for z in range(6,N+1,2):
    f=[]; d=2
    while 5*(d-1)<=z-1:
        q,r=divmod(z-1,d-1); p=q-2
        if not r and p%2 and prime[p]:
            f.append(d*p)
        d*=2
    for j in range(2,len(f)+1):
        first.setdefault(j,(z,f))
assert [first[j][0] for j in range(2,7)]==[16,64,316,316,1689346]
assert first[5][1]==[626,412,344,304,192]
```
