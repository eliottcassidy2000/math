# Physical one-bit measurements after the 39 chess-line parities

At the first composite Fermat circle $N=2^{32}+1$, take the radius-33 five-tap encoder and its marked generator. The input kernel has dimension 64. Write its first 64 bits in row-major order on an $8\times8$ board. Reading its four families of ordinary chess-line parities leaves 25 free bits. Fix a known reference boundary with the observed line readings. A single physical site in the cyclic kernel word asks a binary linear question about the difference from the reference. A known target in the image code works as well after subtracting any fixed preimage. [Encoder and recurrence](PENTAD-AUTOMATA.md) · [Board and ghost basis](../chess_four_line_rank39_knight_probes_20261204/README.md)

**PROVED, with explicit positions.** Exactly **30** fixed physical site readings suffice to recover the entire board even if one answer is deliberately reversed. This is also the minimum when site choices are adaptive or arbitrary Boolean questions are allowed. Without corruption, 25 questions are necessary and sufficient.

Use the translated eight-cell ghost at row-major addresses $1,2,8,11,16,19,25,26$. Its 25 translates by $8r+c$ with $0\le r,c<5$ form a basis for differences of boards having identical scans. In their row-major basis take the shortened binary Hamming code with check columns $1,2,\ldots,30$ in five bits. The columns at $1,2,4,8,16$ are parity bits; the other 25 coordinates carry the ghost coefficients in order. Each desired question has a physical realization. In Hamming-coordinate order its zero-indexed positions are

```text
36782175 77609986 1 17472668 40776223 2592727
12991028 62873553 6 14736630 739432 29712779
36282933 33820113 53228715 5917125 21058473 24288424
5884681 18546844 41845385 13231682 2514700 71444796
15887291 48 57477401 7495584 30713424 55
```

Take the XOR of the indices of all 1 answers, after subtracting the known reference vector. The result locates the incorrect answer or is zero if all are correct. For the lower bound, each of the $2^{25}$ possible hidden boards has $n+1$ distinct length-$n$ transcripts under zero or one reversed answer. This remains true adaptively: two distinct error times give transcripts differing at the earlier error, where previous answers and the question agree. Transcripts belonging to different successfully decoded boards must be disjoint. Hence $2^{25}(n+1)\le2^n$; $n=29$ fails.

There is also an existence proof uniform over **every** rank-39 binary measurement of the 64-bit boundary. Let $H$ be any remaining 25-dimensional linear space of phases, $B=2^{25}$ and let $n_z$ count sites realizing functional $z\in H^*$. The nonconstant Fourier coefficients of $n$ on $H^*$ are the unnormalized phase correlations, at most $2\sqrt q$ in absolute value for $q=2^{32}$. Parseval gives $\sum_z(n_z-N/B)^2\le4q(B-1)/B$. Thus the fraction of missing questions among the $B-1$ nonzero questions is at most $4qB/N^2<1/32$. Change the 25 coordinates of a systematic shortened Hamming generator by a uniform invertible linear map. Each of its thirty nonzero questions is uniform among the nonzero functionals. With probability at least $1-30/32>0$ they are all realized. Its questions are distinct since the dual of the shortened Hamming code is a punctured simplex code of minimum distance at least 15. This theorem allows a different set of physical positions after changing the 39 readings. [Character bound](PETERSEN-WALK.md)

## Prediction frozen before the full physical census

For this particular ghost basis, treating the physical columns as independently chosen uniform 25-bit questions predicts mean multiplicity 128 and typical deviation about 11.3 in a full revolution. It predicts that all $2^{25}$ binary questions occur, with minimum between 55 and 85, maximum between 175 and 210, and that the *first prefix* containing every question has between 420 million and 800 million sites. These are finite forecasts. The Parseval theorem above only proves that fewer than one in 32 nonzero questions can be absent. The first 30 selected Hamming witnesses above were already known at the time of this forecast.
