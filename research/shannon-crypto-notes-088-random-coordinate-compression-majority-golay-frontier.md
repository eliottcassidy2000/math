# Random-coordinate compression: exact one-bit optimum and Golay sphere frontier

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000088-unconditional-key-agreement-concrete/README.md. Transfer only the abstract problem of storing a short summary and answering a later uniformly chosen coordinate. This is ordinary finite rate-distortion geometry, no cryptographic claim or attack.

Let X uniform on {0,1}^N. Encode it as b bits; later a decoder gets that message and a uniform independent named coordinate i and tries to return X_i. Optimal deterministic decoder corresponds to at most M=2^b reproduction words, one for each message, and optimal encoder chooses nearest word by Hamming distance. Randomization cannot improve expected success because fix joint random seeds (or average over deterministic protocols).

## Linear versus nonlinear exact one-bit law
If encoder is a linear sketch of rank≤b, then each coordinate is either determined (unit vector in row span) or still uniform conditioned on output. At most b coordinates determined, so best success exactly 1/2+b/(2N), achieved by b coordinate reads.

For arbitrary one-bit encoder, two reproduction words u,v at distance d give expected nearest distance N/2−E|S_d|/2, S_d sum of d independent ±1. Coordinates where u,v agree contribute independent mean1/2; on differing coordinates the nearest distance is min(Bin(d,1/2),d−Bin)=d/2−|S_d|/2. E|S_d| is nondecreasing by conditional Jensen, with equality between consecutive odd d and next even d (increment precisely Pr(S_d=0)). Thus antipodal words attain optimum; one bit is majority after translating by u. Exact success:
    1/2 + E|S_N|/(2N)
    =1/2 + 2^(−N) binom(N−1,floor((N−1)/2)).
For even N, separation N−1 ties N; for odd N only N maximal. The binomial identity follows from random walk increments or summing the tails. As N grows advantage ~1/sqrt(2πN), versus linear advantage1/(2N): nonlinearity changes the order of information gain. More generally for weighted coordinate sampling, take all positive-weight coordinates opposite between the two words; adding an independent weighted sign to a symmetric sum cannot decrease its expected absolute value.

## Exact sphere-bound-optimal budgets
For any M-word codebook, at most M V(N,r) inputs within distance r, where V(N,r)=Σ_{j<=r}binom(N,j). Therefore expected nearest distance ≥Σ_{r>=0}(1−M V(N,r)/2^N)_+. Whenever a codebook has disjoint radius-R Hamming balls and covers at radius R or R+1, it attains every needed lower bound for its relevant radii (for packing≤R, union counts exact, then covering). This includes perfect Hamming code lengths2^h−1 with b=N−h. Exact success 1−1/(N+1). For N=7,b4 this is7/8.

At N23,b12 use binary Golay code, with explicit basis vectors z^i g(z), i=0,...,11 where g=1+z+z^5+z^6+z^7+z^9+z^11. Direct exhaustive weight count of 4096 sums: 1,253,506,1288,1288,506,253,1 at weights0,7,8,11,12,15,16,23. Minimum distance7 and V(23,3)=2048 prove disjoint balls3 cover all. Exact optimal expected wrong-coordinate probability
    [23+2·253+3·1771]/(23·2048)=127/1024,
success897/1024=0.8759765625. Thus the 23-site 12-bit Golay budget beats the seven-site four-bit Hamming success by exactly1/1024 (different rates, not direct dominance). At N24,b12 append even parity to the code; minimum8, cover radius≤4 because the punctured code is perfect radius3. Balls3 disjoint. Exact average nearest distance [24+2·276+3·2024+4·1771]/4096=13732/4096, giving optimal random-coordinate success1−3433/24576. All optimality is over arbitrary reproduction codebooks, not only linear codes. Encoding by a nearest codeword is not a linear sketch even when the codebook is linear.

## Three archive roots
- [a4-puncture-bit-cross-orientation-margin.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a4-puncture-bit-cross-orientation-margin.md): the A4 one-bit read charges a specified orientation margin; here random coordinate read has a sharp finite unrestricted bit cost.
- [annealed-biased-majority-connected-patch-census.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/annealed-biased-majority-connected-patch-census.md): majority versus rare flags has an exact threshold in the forest model; here majority is provably optimal for one bit on an independent uniform word.
- [bsd-frobenius-phase-banks-exact-orbit-span.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-frobenius-phase-banks-exact-orbit-span.md): the Frobenius phase span is a linear criterion, whereas the nearest-center encoding gains over every linear sketch, so these resource classes must not be conflated.

Peer connection: exact named Walsh-sign recovery and conditional independence count complete reconstruction; this theorem instead prices random-coordinate agreement and shows why a one-bit nonlinear aggregate can reveal weak information about many sites. The 23/24 distinction is a literal Hamming-ball boundary, not a sporadic group classification.
