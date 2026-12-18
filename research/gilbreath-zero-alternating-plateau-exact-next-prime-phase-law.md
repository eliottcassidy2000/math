# Exact next-prime phase law on the zero-alternating plateau

For the [zero-alternating high plateau](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-zero-alternating-plateau-first-wheel-cycle.md), the half-gaps repeat (h,h,b,b), with b≥2h. Write t=h+b. For any odd prime p not dividing t, the exact longest p-avoiding interval, maximizing over the starting residue and the four phases, has

    p + |u−p| − 2 half-gaps,
    k ≡ −h/(2t) mod p in [0,p),   v=4k+1,
    u=min(v,4p−v).

In particular the universal maximum is 2p−3; the case h=33,b=72,p=11 has u=1 and gives exactly 19.

The four endpoint phases have offsets 0,2h,4h,4h+2b in prime units and full advance 4t. Anchor a forbidden endpoint at the block origin. Modulo the 4p-position clock there are precisely four hits, at 0, v, 2v, and v+2p. The last offset differs from the second by 2t, a half-period on the value clock modulo p. Translating the positions by −v gives the symmetric set {0,2p,±v}. Its successive gaps alternate in the sense of the multiset u,u,2p−u,2p−u. A gap of g between forbidden endpoints contains g−1 usable endpoints and g−2 half-gaps. Any starting residue corresponds to shifting the period origin by some whole block since p∤t, so the maximum over phases and residues is exactly as stated. Integer replay checked 10,136 nonzero-period residue pairs through p=47.

The universal maximum is attained near the first old-wheel cap. For an old odd primorial W and its next prime p, set t=W and h to the greatest positive multiple of 3p at most W/3, when it exists. The old wheel permits the rail since 3|h, while k=0 on the new prime. CRT preserves the old wheel together with the new prime's exact longest window. The cap is within 3p of the first old-wheel cap. This is a sieve construction, not a prime realization.

For actual prime runs on this rail with half-gaps at most H, let p be the least odd prime not dividing t. The preceding odd primorial divides t≤3H/2, so the prime number theorem gives p≤(1+o(1)) log H. If the run starts above p its length is at most 2p−3. If p itself occurs, at most three gaps precede it when t≥p, since four span 4t>p; allow one linking gap from p to the following p-avoiding run. Thus the bound is 2p+1, with the lone small case t=3,p=5 harmless. The unconditional ceiling for this specific shape is **(2+o(1)) log H** at arbitrary starting height. No bound on all high plateaux or the Gilbreath leading boundary is implied.
