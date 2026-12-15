# A birthday threshold for erasures in the dyadic terminal trace

[A general random-erasure recursion](https://github.com/eliottcassidy2000/math/blob/769d756a785289f1022b7c5f42c07976c0347e87/research/gilbreath-random-terminal-erasure-dimension-law.md) computes the entire ambiguity law. Here the [raw terminal code](https://github.com/eliottcassidy2000/math/blob/310951ba35eed89bafbea603a83e41f4ae0c8ffe/research/gilbreath-known-carry-terminal-trace-distance.md) gives a closed family and exposes two distinct asymptotic scales. All statements concern erased readings with a known, genuinely binary incoming word. They are not estimates for prime gaps or heat.

## Dyadic deficit: independent parity groups

Let P and M be powers of two with M<=P, and let L=M-H with H a positive power of two at most M/2. Read exactly one full chronological block of P terminal bits. Put q=P/M. The code has q identical repeats of the length-M word, because

    (1+w)^(P-L) = (sum_(j=0)^(q-1) w^(jM)) (1+w)^H.

In length M a word is divisible by (1+w)^H=1+w^H exactly when its XOR in each residue class modulo H is zero. Hence each residue class is an independent even-parity group of size s=M/H. Physical erasures reduce first to an effective erasure only when all q copies are lost. With common physical loss probability epsilon this gives x=epsilon^q, independently for the M effective positions. A group with e erased effective positions hides max(0,e-1) suffix dimensions. Consequently the exact recovery probability is

    [(1-x)^s + s*x*(1-x)^(s-1)]^H.

The full ambiguity-dimension generating polynomial is the Hth power of sum over e=0,...,s of binom(s,e) x^e (1-x)^(s-e) z^max(0,e-1). For heterogeneous loss probabilities, replace each group's binomial law by its Poisson-binomial law using the products across repeats.

## Consequences for scale

If H is fixed and M*x tends to lambda, the recovery probability tends to [exp(-lambda/H)(1+lambda/H)]^H. In particular at width P-1 the physical erasure scale is 1/P, even though there is a full round of P readings.

If H tends to infinity and H*binom(s,2)*x^2 tends to lambda, then s*x tends to zero. The probability of at least two effective erasures in one group is binom(s,2)*x^2*(1+o(1)), so overall recovery tends to exp(-lambda). For q=1 and H=M/2 this is the familiar pair-loss scale M^(-1/2), rather than M^(-1) at deficit one. In general the physical scales are the corresponding effective scales raised to 1/q.

## General deficit and a constant-rate obstruction

If M is the least power of two >=L but H=M-L>0 is not a power of two, put K equal to the least power of two >=H. Length-M words satisfying all individual class parity checks mod K lie in the code, since (1+w)^K is divisible by (1+w)^H. Thus two effective erasures in one class still suffice to make recovery fail; the displayed probability with K in place of H is an upper bound when K<M. More exactly, reducing the word modulo 1+w^K leaves its K class parities, which must belong to the shorter length-K code with deficit H. For a realized erasure pattern, take sum max(0,e_j-1) across classes, then add the dimension hidden in that shorter code when the jth parity is treated as erased iff e_j>0. This is a one-step wide grouping of the general binary recursion.

Independently, for every P,L let d be the least power of two >=P/L. The raw code contains all d-fold repetitions of arbitrary length P/d words, since L>=P/d. Erasing all d copies of any one coordinate therefore loses injectivity. With one chronological round, the success probability is at most (1-epsilon^d)^(P/d). At a fixed positive rate L/P bounded below, d is bounded, and exact recovery tends to zero exponentially for every fixed epsilon>0. A fixed amount of redundancy in block length does not give a positive erasure threshold in this Pascal family.

## Exact replay

For P=2,4,8,16, every power of two M between 2 and P, and every power of two H<=M/2, enumerate the 2^P erased-age masks. On each mask, eliminate the surviving rows of the raw Pascal generator: entry (i,j) is 1 iff i is a bit submask of P-L+j, for 0<=i<P and 0<=j<L. Independently count all-lost copy residues and sum max(0,e-1) in the H groups. The two ambiguity dimensions agree on all 656,948 tested masks across these parameter tuples.
