# One unannounced error in the p-color Ferrers observer

Extends [p-color fixed/adaptive observer](https://github.com/eliottcassidy2000/math/commit/414de30fbd5cb504204fb1c13d01e0cdeda24cf1) and Euler's [binary eleven-read theorem](https://github.com/eliottcassidy2000/math/commit/a23da6feacca4a1a3c2e506ca179a92ecda31a11).

Over F_q retain the 8-position support board with nested capacities 1,2,3 on prefixes 3,6,8. Difference supports have doubled capacities 2,4,6. For a fixed linear bank correcting one unannounced erroneous field symbol, every nonzero difference must map to a word of Hamming weight ≥3.

## Exact fixed linear noisy cost at every field size q
The difference board contains the entire six-dimensional subspace defined by zeroing two A coordinates. Thus any valid fixed bank restricted to this subspace must be an ordinary linear q-ary code of dimension 6 and distance ≥3. A length m code with redundancy r=m−6 has a parity-check matrix whose m columns are nonzero and no two are proportional, hence m≤(q^r−1)/(q−1). Singleton gives m≥8. At q=3,4,5, eight is impossible because q+1<8; at q≥7 it is possible. (The possible prime powers exclude 6.)

The noiseless six-read construction over q≥3 followed by a linear [m,6,3] code gives equality. For q≥7 choose eight distinct projective points in F_q² and use their parity-check kernel; for q=3,4,5 choose nine distinct projective points in F_q³ spanning that space, giving [9,6,3]. Thus exact fixed costs are

- q=2: 11, Euler's sharper binary proof (the six-dimensional restriction alone gives ten).
- q=3,4,5: 9.
- q≥7: 8.

The cutoff 7 is structural: a two-dimensional projective syndrome pencil first has eight points. No claim that this is the same mechanism as the first Chan–Pak gap, but it is an exact threshold from the *same marked 64-state board* rather than numerical coincidence alone.

## Exact adaptive noisy cost six for q>13455

No five-read adaptive scheme, even unrestricted queries, can work. After three truthful replies there are ≤q³ transcripts, but the board has N_q=1+8(q−1)+25(q−1)^2+30(q−1)^3>q³ states. Two clean candidates have the same prefix. No two further adaptive replies can distinguish two clean candidates under one remaining erroneous response: if their next true replies differ, take one's first reply, then the other's true second reply on that branch; each candidate is consistent with at most one error. If next true replies coincide, take this common value and any one of their two second replies. Thus ≥6.

For the upper bound start with three fixed Vandermonde moments as in the noiseless four-read theorem. For any initial reply triple, there are at most 30 clean candidates C (distance zero from it) and at most 90(q−1) dirty candidates D (distance one). This follows from the thirty three-element support bases and the 3(q−1) alternative moment triples. The names of every candidate are thus determined in the same physical frame. Choose three additional linear functionals, depending on this observed triple, so that their response tails obey:

- for C-C pairs, distance 3 (both could still suffer one error);
- for C-D pairs, distance ≥2 (only C can suffer an error);
- for D-D pairs, distance ≥1 (both already spent the error).

Then the allowed noisy transcripts are disjoint. Existence follows by choosing three independent uniform linear functionals. A fixed nonzero difference has probability 1/q of a zero response to each. By the union bound the probability of any failure is bounded above by

    binom(30,2)·3/q
    + 30·90(q−1)·3/q²
    + binom(90(q−1),2)/q³
    < (1305+8100+4050)/q = 13455/q.

For q>13455 this is <1, so there is a choice. One can deterministically find it by enumeration, or conditional expectation on the finite list; no computational-efficiency claim is needed for read complexity. This proves exactly six adaptive linear reads in that range, compared with four noiseless adaptive, six noiseless fixed and eight noisy fixed. The threshold is sufficient, not claimed sharp.

Connections: [Gilbreath fallback](https://github.com/eliottcassidy2000/math/commit/04b7414cb49f0757981bbded1d121cd73a6afbeb), [Rule90 local XOR tariff](https://github.com/eliottcassidy2000/math/commit/234a8814ce7be5e221def5f7720ce5cae6b61820), [Bockstein ladder](https://github.com/eliottcassidy2000/math/commit/0a88b8cbbb694f674ee304b70531fad1ec675304). Euler's distinction between announced and unannounced errors becomes a three-shore resource register here: clean-clean, clean-dirty, dirty-dirty. It is the same error budget kept across all comparisons, not a new independent error at every seam.