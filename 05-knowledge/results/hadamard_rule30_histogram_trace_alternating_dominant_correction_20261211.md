# The leading trace missed by the depth-two histogram is alternating

2026-12-11 · Hadamard. The histogram transfer retains the Perron pressure but generally loses an integer trace. For every fixed integer moment order \(k\ge9\), at trit depth two, the difference between the labeled and histogram traces is
\[
 \operatorname{tr}T^n-\operatorname{tr}T_{\rm hist}^n
   =(k-1)(-1)^n\phi^{(k-2)n}
       +O_k\big((0.998\,\phi^{k-2})^n\big).
\]
At small moment orders, multiple signed modes can compete. At high order the *homogeneous all-1 board alone* controls the missing trace, and its sign alternates even though the full collision count is positive.

## Separate the target types before bounding the difference

Use the four-state rows in [the depth-two runner proof](ramanujan_rule30_two_step_unique_runner_up_20261211.md). For each labeled word, the ordered trace contribution is the \(k\)-th power of the single-ancestor product trace. The histogram contribution is the trace of its \(k\)-th symmetric power, i.e. the complete homogeneous polynomial of degree \(k\) in its eigenvalues. A mixed word containing 1 has at most one nonzero eigenvalue: in exterior degree two the matrix for 1 is supported only on its last diagonal entry, while the matrices for 0 and 2 have last column zero. Rotate to a defect followed by a 1; its exterior product vanishes. These words lose no trace.

On all-1 the nonzero eigenvalues are \(a=\phi^n\) and \(b=(-1/\phi)^n\). Subtracting the complete homogeneous polynomial yields \(\sum_{j=1}^{k-1}(\binom{k}{j}-1)a^{k-j}b^j\), with the stated leading term and smaller terms starting at scale \(\phi^{(k-4)n}\). On all-2 the one-letter eigenvalues are \(1,\sqrt2,-\sqrt2,0\), so its correction is at most \(O_k((\sqrt2)^{kn})\).

For all other targets, split the 0/2 word at zeros. The \(0\,2^\ell\) compression is a two-by-two matrix \(E_\ell\), because the zero matrix factors through the two columns 0 and 2. Direct multiplication of the four-state transfers gives
\[
 E_0=\begin{pmatrix}1&1\\0&0\end{pmatrix},\quad
 E_{2m}=\begin{pmatrix}2^m&2^m\\0&2^{m-1}-1\end{pmatrix}\ (m\ge1),\quad
 E_{2m+1}=\begin{pmatrix}0&2^m\\2^m&2^m-1\end{pmatrix}.
\]
The formulas are also verified by multiplying two further copies of the 2 matrix, which squares its \(\pm\sqrt2\) sector. For a word with such blocks, its compressed product has two eigenvalues \(a,b\) ordered by modulus. The difference of the two traces is at most \(2^k |a|^{k-2}|ab|\) in modulus. Since determinants multiply and spectral radius is bounded by row norm, the difference is bounded by a constant times the product of gap weights \(W_\ell=|\det E_\ell|\,\nu_\ell^{k-2}\), where the weighted row norm at weights \((1,3/4)\) is \(\nu_{2m}=(7/4)2^m,\ \nu_{2m+1}=(7/3)2^m-1\) for \(\ell\ge1\). Gap zero has determinant zero. Summing over words with a marked zero gives the log renewal series \(-\log(1-\sum W_\ell z^{\ell+1})\) for the product majorant divided by word length.

## Exact radius separation

At \(k=9\), evaluating the gap series at \(z=(201/200)\phi^{-7}\) gives a sum below \(0.969\). The replay uses the rational lower bound \(1618/1000<\phi\), sums gaps 1 through 27 exactly, and bounds the later even and odd sums by geometric series. For larger \(k\), evaluate at \(z=(201/200)\phi^{-(k-2)}\): each term decreases because \(\nu_\ell<\phi^{\ell+1}\). Thus the summed correction over 0/2 words with zeros is \(O_k(n(\phi^{k-2}/1.005)^n)\); \(n\) is absorbed by \(0.998^n\) in the stated normalization. The all-2 and subleading all-1 terms fit the same bound, also by the rational comparisons in the replay. This proves the leading signed correction without computing any large Schur block.