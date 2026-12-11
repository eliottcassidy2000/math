# The four-port +2 switches carry three different Collatz prefix families

December 11, 2026. This uses [the four-port nine-vertex board](https://github.com/eliottcassidy2000/math/blob/9b097a23de30eac6cae24d72b97561009b546ba9/05-knowledge/results/shannon_chan_pak_four_ports_cubic_physical_plus_two_20261211.md), and extends [Euclid's three-port prefix lift](https://github.com/eliottcassidy2000/math/blob/c3f0ba234a3760636552eeed5af017214b2c1660/05-knowledge/results/euclid_chan_pak_three_port_collatz_prefix_lift_20261211.md) in both supply and the number of possible leading runs. Use the shortcut Collatz map T(x)=x/2 on even x, (3x+1)/2 on odd x. A parity word lists the input parity at each successive step.

At fixed sufficiently large tournament order N, for each word of length D in any one of the three families starting
    11101,    11110,    111110
there are Ω(N³/2^D) pairwise disjoint literal switches (H,H+2) with that word at H+2, for 6≤D≤floor(log₂(N−5))−3. In every case H falls below itself after exactly two shortcut steps. The statement is about finitely prescribed itineraries, not Collatz convergence.

## The odd-base read

For the four widths (k,m,r,l) in chain order (7,5,2,6), expanding the exact run tensor in exponential bases gives the following entire odd-base sector:
    (1,1,1,1): −1
    (1,3,1,1): 2
    (1,1,3,1): 2
    (1,3,3,1): 2.
Every other term is divisible by 2^D whenever all four widths are ≥D. Putting X=H+2, this gives
    X+1 ≡ 2(3^m+1)(3^r+1) (mod 2^D).
These four coefficients can be read by the inclusion–exclusion tensor replay in the four-port note. A direct modular calculation checked all 1,296 (m,r) in [44,79]² with (k,l)=(44,45), modulo 2^39.

Now v₂(3^j+1)=1 for even j and 2 for odd j. The number of initial consecutive odd steps of X is therefore 3,4,5 according as zero, one or two of m,r are odd, since T^j(X)=3^j(X+1)/2^j−1 during this run. For both even, each (3^j+1)/2 is 1 mod 4, hence X≡7 mod 32; the parity prefix is 11101. For one odd X≡15 mod 32, giving 11110. For both odd X≡31 mod 64, giving 111110. For the lower count H, the identity gives H≡5 mod 8 in all cases. It rises at the first step, then the second equals (3H+1)/4<H.

## Filling, and counting, all allowed continuations

For even j, (3^j+1)/2 takes every value 1 mod 4 modulo 2^u as j ranges over one even progression mod 2^(u−1). For odd j, (3^j+1)/4 takes every odd value mod 2^u as j ranges over the odd progression mod 2^u. These statements follow because 9 generates the residues 1 mod 8 modulo any power of two: v₂(9^v−1)=3+v₂(v) for v>0 by the factorization of successive squares and then an odd power. More explicitly, the even rule applies for u≥2 and the odd rule for u≥1.

The first D shortcut parities depend bijectively on X mod 2^D: given the first parity, the corresponding affine step sends that parity class bijectively to residues mod 2^(D−1), because its odd multiplier is 1 or 3 after dividing by 2. Iteration proves the bijection. Fixing m with the appropriate parity, the modular product rule then realizes every one of the desired residues X: take r even with m even for 11101, take r odd and m even for 11110, and both odd for 111110. The resulting eligible r form one class of modulus 2^(D−4), 2^(D−4), or 2^(D−5), respectively.

To keep the same tournament order, put s=N−5. In the cubic packing box choose k in [s/8,s/8+s/1000] and m in [0.16s,0.17s] with the required parity; vary l in [s/4,s/3] and let r=s−k−m−l. This rectangular sub-box obeys t/4≤m≤t/3 for t=s−k−l and all sufficiently large s. Thus every tuple remains in the already-proved disjoint packing. There are Ω(s²) choices of (k,m). For each, varying l runs r over a consecutive interval of length s/12+O(1), which has Ω(s/2^D) hits in the selected residue class in the stated range. This gives the uniform Ω(N³/2^D) supply. The change 3→4→5 of the odd run is the sum of two independent unit valuations, not evidence that all tournament counts or all Collatz seeds have this form.
