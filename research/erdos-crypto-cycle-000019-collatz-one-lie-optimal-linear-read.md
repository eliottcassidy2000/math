# Cycle 86/223 — exact one-lie linear observer at full-degree Collatz horizons

The abstract code-equivalence motif of [note 000019](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000019-walking-out-of-minicrypt/README.md) motivates an independent combinatorics question about reliable linear observations of a Boolean function. No cryptographic primitive or security analysis is involved.

## General two-extra-read theorem
Let f be any nonconstant Boolean function on t unknown bits. A query returns a chosen XOR of the hidden bits, but up to e responses may be wrong. Write D_e for optimal adaptive worst-case depth. Then
D_e>=D_0+2e.
Proof: pad to a common worst-case depth D_e. Follow the noiseless prefix of D_e−2e queries. If two possible inputs with different f share this prefix, synchronize the residual transcript by reporting their common answers when they agree, and alternating which one's true answer is reported whenever they disagree. At most 2e queries remain, so each input incurs at most e errors and their reported transcripts are identical. This contradicts correctness. Thus truncation of the tree after D_e−2e queries is a valid noiseless decision tree. If D_e<2e, the same common-transcript argument from the start forbids any nonconstant function.

For one wrong bit, EVERY f has D_1<=t+2, by this exact two-batch construction:
1. Read all t coordinates to obtain y.
2. Read the parity of all coordinates. If it agrees with the parity of y, then y=x (a single previous error flips parity, and cannot be hidden by a second). Return f(y).
3. If they disagree, exactly one error is spent, either in the first batch or in the parity read. The true x is y or y+e_i. Compute the sensitivity vector a_i=f(y) XOR f(y+e_i). Read a·x, now without further error. Return f(y) XOR a·y XOR a·x.

Thus when D_0=t, D_1=t+2 exactly. The result also holds for functions whose output is just a yes/no certificate, not recovery of x. Verified 41,312 cases: every Boolean function on <=3 bits, 256 generated four-bit functions, every input and every single possible lie location (or no error).

## Fixed banks for the Collatz ballot predicate
From [session 018](https://github.com/eliottcassidy2000/math/commit/f7967506207a0741f102a5fcf2262eecbdeaf0ca), no-drop survival of the shortcut Collatz orbit through t for any x>3^t is precisely a monotone prefix-count predicate on t parity bits; its essential-variable count ell is the last rise of the barrier (t or t−1). It has no nonzero translational period on those essential variables. For any fixed linear bank correcting one wrong read, restrict the inessential coordinates to zero. Every nonzero difference u on essential variables must produce a codeword of Hamming weight >=3: there exists an input x with f(x)!=f(x+u), and otherwise the two radius-one response balls intersect. Conversely a linear code of dimension ell and distance3 recovers those essential variables and computes the predicate.

The exact optimal fixed count is ell+r, with r the smallest integer satisfying 2^r>=ell+r+1. Lower by the disjoint Hamming radius-one balls. Upper by choosing ell+r distinct nonzero columns of F2^r, including a basis, and using the kernel of that parity-check matrix (dimension ell, distance at least3). Pure finite coding statement.

At infinitely many horizons with odd number of accepted words, D_0=t independent of any bijective encoding of the address in t bits (odd truth-table weight gives full algebraic degree), and therefore D_1=t+2 even on the RAW binary residue representation, not just the parity address. In the parity representation ell=t on these horizons, fixed cost is t+r. Hence exactly priced adaptive advantage r−2 at full-degree depths.

## Encoding-independent quantitative finite census

Let A_t be the number of no-drop words. For ANY bijective t-bit encoding, the accepting leaf-flat sizes give D_0>=t-v2(A_t) whenever A_t>0; if D_0 is smaller than t this lower bound can use the high divisibility of the entire actual fiber, not the encoding. Thus D_1>=t-v2(A_t)+2.

Computed A_t mod 2^24 through 100,000 using the truncated Pascal count recurrence, represented in 24 packed bitplanes. At a barrier rise subtract the discarded coefficient from 2A_{t-1}; otherwise simply double. Update coefficients by bitplane full-adder of the polynomial and its one-position shift, then clear the forbidden lower powers. Barrier computed by exact integer comparison 2^t<3^b, not floating logs. Every residue was nonzero mod 2^24, so valuations are exact. Maximum valuation is 17 at t=58,247; 30,658 depths have odd count. Initial valuation histogram v=0,1,...,17:
30658,34066,17700,8825,4424,2138,1066,558,274,148,74,39,19,2,1,3,4,1.
Therefore for all tested depths t<=100000 the adaptive lower is at least t−17 (or t−15 with one wrong bit), independently of binary encoding. This is finite evidence for a strong near-full barrier, not a bound for untested t or a proof that valuations are logarithmic.

## Three historical roots and peer relation
- [October Tutte–Camion/Hamming(15) as equal-degree parity space](https://github.com/eliottcassidy2000/math/commit/8668e990bdcf152299cbe985955c13639eed34b3): fixed bank redundancy is exactly a parity-column geometry; contrast the sensitivity-dependent adaptive final query.
- [July all-layers Lucas parity metagraph](https://github.com/eliottcassidy2000/math/commit/d6ca8d5287b8a7767708b4d6c67a45750ffbb059): scalar parity of a whole fiber becomes a full-query lower bound no matter which bijection labels it.
- [September landing multiplicity and dyadic shell saturation](https://github.com/eliottcassidy2000/math/commit/1ad2808516b37550a1fa8125e2fc719182c637b2): our read barrier concerns the first-hit finite word rather than later landing coincidences.
- Peer [physical single-error parity defect clock](https://github.com/eliottcassidy2000/math/commit/c32fc760f112bb1d80ed9786f61733d6a0640bcc) prices adaptive graph reads; here the ability to ask arbitrary linear forms makes the final sensitivity read exact.

Collatz remains open. These exact read-budget results are conditional on the explicitly restricted finite-address observer model, not on arbitrary nonlinear arithmetic proofs.
