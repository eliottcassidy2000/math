# 000191: Both signed Collatz matrix families are mortal at every modulus

Cyclic traversal 3/223. Source [Mortality of 2×2 integer matrices is undecidable](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable), pinned release. Read intro, idea, boundary, machine model, marked walk, four-prime leading-term lemma, phase switches, matrix sandwich, continued-fraction digits and alternating separator carry lemma. No Lean build. We isolate and extend the source's benign Collatz three-matrix example.

For signs s=±1 set E=[[1,0],[0,2]], O_s=[[3,s],[0,2]], v=(n,1)^T, u=(1,-1) and R=vu. Then R W R=(uWv)R. Over integers the paper's parity-denominator argument makes such a sandwich zero iff the actual shortcut orbit reaches 1 (for positive n, allowing the empty W for n=1). We prove that for EVERY integer n, EVERY modulus m>=1, and BOTH signs, some word W in E,O_s gives uWv=0 mod m. Consequently the modular mortality test always returns yes. The word can depend on m; this does not assert integral mortality or integer Collatz.

## 1. Three independent parts of the modulus

Write m=2^k 3^j q, gcd(q,6)=1. Take the first k actual shortcut steps from n. Their integer matrix product maps v to 2^k(T_s^k(n),1)^T, so any further integral matrix word preserves divisibility by 2^k. It suffices to reach slope 1 on the odd part.

On q, E acts on the affine slope as x/2 and O_s as (3x+s)/2. Both are permutations. Their positive semigroup is therefore a group; it contains D(x)=2x and C(x)=3x+s. The maps CD and DC have the same slope 6 and translations s,2s respectively. Thus DC (CD)^(-1) is translation by s. Since s=±1, this is transitive on the entire residue ring. Any assigned target can be reached from any source modulo q using a positive word.

On 3^j, the map O_s has fixed point -s and multiplier 3/2, so O_s^j sends EVERY residue to -s. For s=-1 no further steps are needed; for s=+1 follow it by E^e where 2^e=-1 mod 3^j. One may take e=3^(j-1) for j>=1, from the binomial lifting of -2≡1 mod3. If j=0 take the suffix empty. This suffix is invertible modulo q. Prescribe the unique preimage of 1 modulo q under that suffix, use transitivity to reach it, then append the suffix. The original 2^k factor survives all the integer products. Since the slope denominator is a power of 2 and is a unit on the odd part, uWv is divisible by 3^j q and by 2^k, proving the assertion.

Equivalently, the congruence closure of each rank-one sandwich orbit contains zero, even when the integral orbit misses it. Over the prime-to-six odd ring the exact unrestricted affine group is translations semidirect <2,3>; the independent odd-branch-only tournament automorphism model has a much smaller linear group and the parity guard is not part of this unrestricted semigroup.

## 2. Exact dyadic first-hit fence

Fix k>=1. For an arbitrary length-L word, a first wrong button after h correct steps, 0<=h<L, gives upper-coordinate valuation exactly h: before it both coordinates had common factor 2^h, then the wrong button makes the reduced upper entry odd while the lower entry becomes even. Every later button multiplies that odd numerator by an odd number and adds either zero or an even number. Hence v2(uWv)=h. If the word is entirely correct, uWv=2^L(T_s^L(n)-1). Thus the shortest SINGLE sandwich word modulo 2^k has length exactly
    min { L in [0,k] : L+v2(T_s^L(n)-1) >= k },
with v2(0)=infinity. Any qualifying word of length <=k must contain no wrong button. This is not a formula for shortest general products with several R factors and accumulated scalars. It is an actual parity-sensitive finite receipt, in strong contrast to the odd-modulus transitivity. A fixed mod-2^k observer can determine whether a candidate word of length <=k respects the guard, but it cannot distinguish an eventual true hit from a correct k-step prefix.

Proof also covers signed negative inputs; no positivity assumption is needed for this congruence calculation.

## 3. Finite replay

For both signs, m=1..160 and n=0..min(m,40)-1, BFS in pairs (a,b) mod m from (n,1) under (a,b)->(a,2b) and (a,b)->(3a+s b,2b). Stop at a=b. All 11,240 charts had a witness. Largest shortest length in this particular census was 10 at s=-1,m=107,n=14. This is independent finite verification of universal congruence reachability for the sandwich, not a global length bound.

## 4. Archival dictionary and peer context

- [November 27 tournament-class tables](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/collatz_modular_multiplication_tournament_classes_20261127/README.md): the two-odd 9/4 carousel orbits and their converse choices have named difference marks. Their group is only a selected branch. Adding both choices and closing the finite semigroup generates translations, joining every residue on the prime-to-six chart.
- [Quarter traces and 9/4](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/README.md): the equal 3/4 slopes of mixed words differ by a 1/4 carry. That discrepancy, after invertible rescaling, is precisely the unit translation mechanism above.
- [Twin-sandwich wheel duplication](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/collatz-rail-twin-sandwich-wheel-duplication-and-square-sieve.md): the 3/4 rail forces a prime support fan while the 3-adic coordinate loses information. The suffix here deliberately forgets all 3-adic initial information; the dyadic coordinate instead remembers the first wrong branch. Neither phenomenon converts the wheel's necessary exclusions into certified descent.
- Compare the immediately preceding [190 Schreier mark theorem](https://github.com/eliottcassidy2000/math/commit/5308594837485698a61c7fc7abd336743d0da063) and Euclid's countable tagged-block tower: local finite observations can agree all the way across the residue family while actual global recurrence remains an open issue. The promising information carrier is the moving integer-height/denominator first-hit mark, not merely a richer fixed finite modulus.

Next cyclic index 192.
