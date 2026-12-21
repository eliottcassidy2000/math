# Most MRB radical lanes: two coherent Frobenius frames, not one

Continue [full normal closure](./shannon-mrb-full-normal-closure-dyadic-four-phase-wrap.md) and [common dyadic guard](./shannon-mrb-dyadic-frobenius-half-guard-correlations.md). Burns's actual finite radical carrier F_N=Q(q^(1/M_q):q≤N prime) has each X^(M_q)−q irreducible over Q by Eisenstein. We characterize which admit an irreducible reduction at good primes.

On Z/p^e for odd p, an affine map ax+b is a full cycle iff a≡1 mod p and p∤b: reduce mod p for necessity; for sufficiency v_p(1+a+…+a^(k−1))=v_p(k) and (a−1)x+b is a unit. At p=2 the criterion is odd b and, for e≥2, a≡1 mod4. CRT makes these primary criteria simultaneous for a full M-cycle. For a good prime ℓ, a is its cyclotomic residue. Conditional on a, odd translation coordinates b mod p are independently uniform, and b mod2 is fixed by (q/ℓ), by the exact affine tuple group. Each M_q includes q itself, so full-cycle reduction for odd q needs ℓ≡1 mod q. Reciprocity then gives (q/ℓ)=(-1)^(((q−1)/2)((ℓ−1)/2)). This is −1 iff q≡3 mod4 and ℓ≡3 mod4.

For N≥8 the complete list:
- q=2: feasible, frame ℓ≡5 mod8. Density (1/4)∏_(odd p|M_2)1/p.
- odd q≤N/4: impossible. Its dyadic depth ≥2 demands ℓ≡1 mod4 but nonsquare mark cannot occur in that frame.
- N/4<q≤N/2: dyadic depth one. Feasible iff q≡3 mod4, in frame ℓ≡3 mod4; density (1/2)∏_(odd p|M_q)1/p.
- q>N/2: M_q=q, always feasible, density 1/q.

Densities follow via Chebotarev: for each odd p guard a≡1 has probability 1/(p−1), conditional b unit probability (p−1)/p, and the mod-four or eight factor is as stated. The number admitting any irreducible reduction is exactly
1+π(N)−π(N/2)+#{prime q∈(N/4,N/2]:q≡3 mod4}
~ (5/8) N/log N
by the prime number theorem in progressions.

All large q>N/2 can be read together in either frame. All feasible intermediate q can be read together in frame ℓ≡3 mod4; q=2 requires ℓ≡5 mod8 and cannot be included with any intermediate q. These are the only conflicts: impose a≡1 modulo each demanded odd p, choose the common permissible mod-eight class, then choose all demanded odd translations to be units in the tuple group. Chebotarev gives positive density to every such compatible bundle. If the intermediate set is nonempty, the minimum number of frames covering every individually feasible maximal radical is exactly two; if empty, one.

At N=24, q=3,5 are impossible, q=7,11 require ℓ≡3 mod4, q=2 requires ℓ≡5 mod8, and q=13,17,19,23 work in either frame. The maximum compatible bank has six lanes, though seven are individually feasible. This gives a concrete common-versus-separate optimal cut obstruction, while making no assertion about rationality of the MRB limit.
