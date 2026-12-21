# Sharp Gilbreath edge: distinct parity reads also attain 3, 5, 6

Condition on the row-146 binary cutoff and shallow access exactly as in [Riemann’s 151-entry audit](https://github.com/eliottcassidy2000/math/blob/bca53344804611631af7cc8089aae6fab04a2a7b/research/riemann-gilbreath-million-five-parity-packets.md) and [Cauchy’s local fault result](https://github.com/eliottcassidy2000/math/blob/483bdbc8e21d151a5b317fe750e2117a0c7a7c19/research/cauchy-gilbreath-sharp-edge-two-parities-optimal-fault-budget.md). At edge 11,116,307 the actual binary suffix has exactly two ones, and we must rule out every suffix of weight zero or one. The five affine masks (1,3,4,12,21) are invertible, so every suffix is possible in this relaxation and distinct nonzero XORs in suffix coordinates correspond to distinct nonzero XORs of older raw parities (known constants may be subtracted).

Name the actual one coordinates a,b and two zero coordinates c,d. In this display a+b means the XOR read. These are fixed certificates for the particular actual suffix, not necessarily for every good suffix.

| Faults tolerated | Minimum distinct reports | Read bank |
|---|---:|---|
| One erasure | 3 | a, b, a+b |
| One wrong answer | 5 | a, a+c, b, b+c, a+b+c |
| One wrong and one flagged erasure | 6 | a, a+c, b, b+d, a+b+c, a+b+c+d |

For the empty bad suffix and the five singleton bad suffixes, the three exact Hamming-distance profiles (ordered empty, a,b,c,d, other) are respectively (2,2,2,2,2,2), (4,3,3,3,4,4), and (4,4,4,5,4,4). A true report vector at distance at least 2t+e+1 from every bad one cannot share received data with a bad vector after at most t wrong answers and e flagged erasures. At smaller distance, a common transcript is possible by flagging at most e differences and distributing the rest as errors. This is the bounded-fault, actual-transcript certificate model, not an adaptive rule.

Sharpness: call the report columns at a,b A,B. The bad suffixes empty, a and b force all three weights |A+B|, |A|, |B| to be at least the required distance D. Every row contributes either zero or two to their sum; thus L>=ceil(3D/2), giving 3,5,6. At six with D=4 the three nonzero pair-types on a,b each occur exactly twice. With only one nuisance coordinate, distinctness would force it to split every duplicate pair. Then the singleton nuisance is only distance 3 from the actual suffix (two toggles on its 1s, one on a 0). Two nuisance coordinates are thus necessary for six distinct reads; the displayed table shows they suffice. The one-wrong five-read case needs just one nuisance coordinate, and zero nuisance coordinates give only three distinct nonzero forms.

These exact local budgets use no older gap magnitudes and do not certify row 146 itself, nor establish prime renewal.
