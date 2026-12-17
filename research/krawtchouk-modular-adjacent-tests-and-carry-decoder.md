# Modular Walsh shells: exact adjacent omissions and one probe per digit

The [cubic–quartic modular test](https://github.com/eliottcassidy2000/math/blob/347911a12cfafd46be8f4856253defedef6addcb/research/gilbreath-krawtchouk-quartic-sextic-septic-triangular-shell-classification.md) is one case of an exact adjacent-degree rule. There is also a complementary reconstruction using only **one modular coefficient per base-p digit**, with a carry correction computable from the previously read digits.

Use K_w(j;m)=[z^w](1−z)^j(1+z)^(m−j), with out-of-range coefficients declared zero. This is the degree-w Krawtchouk read, not the unnormalized sum over a j-shell when converting between these requires division by a binomial coefficient divisible by p. In particular the decoder below assumes the stated modular coefficients are actually observable.

## All adjacent digit tests

Fix an odd prime p. At stage i choose 1≤r_i≤p−2 (these may vary by stage). The pairs of coefficients K_(r_i p^i), K_((r_i+1)p^i) vanish mod p at all tested stages i=0,…,k−1 exactly when the base-p digits a_i,b_i of a=j,b=m−j obey a_i+b_i<r_i at each stage. The exact count is therefore
```
(floor(m/p^k)+1) ∏_(i<k)(m_i+1)   if every m_i<r_i below k,
0                                   otherwise.
```
Indeed accepted lower factors have total degree <p^i, so only their constant term enters either probe at the next stage.

For the local first-digit lemma write P=(1−z)^a(1+z)^b with a,b<p and M=(a+b) mod p. Put y=b−a, and write C_j=[z^j]P. The recurrence (j+1)C_(j+1)=yC_j−(M−j+1)C_(j−1) follows from its first-order differential equation. If C_r=C_(r+1)=0 and M≥r, the recurrence runs backwards to C₀=0, impossible. If M<r, it runs backward to C_(M+1)=0 and forward through C_(p−1)=0. The truncation Q through degree M therefore satisfies the *full* equation
```
(1−z²)Q′=(y−Mz)Q.
```
Both sides have degree at most M+1<p−1 (because r≤p−2), and their low coefficients agree with those of the equation for P. At z=1 the order of vanishing of Q is a modulo p by comparing leading terms in the equation, and at z=−1 it is b. These orders are less than p and hence equal a and b as ordinary integers. Thus a+b≤deg Q≤M, ruling out carry. Conversely if a+b<r both coefficients are plainly zero. This is why the argument needs r+1<p, and why simply replacing a+b with its residue does not suffice.

## Recovering the address, not just detecting a blind shell

For known m, read K_(p^i)(j;m) mod p for i=0,…,k−1. Let A,B be the already reconstructed remainders of j,m−j modulo P=p^i. Compute
```
B_i = [z^P](1−z)^A(1+z)^B,
c_i = floor((A+B)/P),
y_i = K_P − B_i                    (mod p),
t_i = floor(m/P) − c_i              (mod p).
```
Frobenius factorization makes K_P = B_i + b_i−a_i, because only the degree-P term from the current factor can contribute besides the known lower factor. Addition gives a_i+b_i≡t_i. Since 2 is invertible, a_i=(t_i−y_i)/2 and b_i=(t_i+y_i)/2, with the representative between 0 and p−1. Append those digits and repeat. This corrects the carry even when the blind-pair no-carry premise fails. For instance at p=5, m=6, j=3 the first factor is (1−z²)^3, so the low digits are a₀=b₀=3 with a carry and the raw first coefficient is zero. The digit recursion still recovers j.

For m≥1 the first ceil(log_p(m+1)) such probes identify j exactly, all at weights ≤m. This number of single F_p reports is optimal even among arbitrary adaptive queries with p possible answers: fewer reports give fewer than m+1 transcripts. The lower bound is clean and assumes the signed outputs are given modulo p with their scale calibrated. This does not settle wrong-report budgets, unknown common amplitude, or the cost of implementing a modular Krawtchouk read on an unmarked tournament.

Both the adjacent-pair criterion (13,749 low-digit cases) and the reconstruction (29,520 indexed shell cases) were independently checked in small prime fields. The claims concern the marked generating polynomial, not prime occurrences or the Gilbreath wall.

## Both carries can be updated without expanding a long prefix

Let f_i(z)=(1−z)^(a_i)(1+z)^(b_i), and let B_i be the coefficient carry above (start B₀=0). The lower-prefix polynomial has degree <2p^i, so to contribute to degree p^(i+1) after multiplying by f_i(z^(p^i)), its only possible degrees are 0 and p^i. Hence the exact updates are
```
B_(i+1) = [z^p] f_i + B_i [z^(p−1)] f_i      (mod p),
c_(i+1) = floor((a_i+b_i+c_i)/p).
```
The algorithm only needs these two states, an accumulating output, the next digit of m, and the next modular read. At fixed p a table of at most p² entries gives the two local coefficients in the first update; the number of arithmetic steps is linear in the number of digits. The coefficient carry B_i must not be confused with the ordinary addition carry c_i: the former is a field value and encodes a contribution from the preceding generating polynomial.

The adjacent-threshold lemma was obtained independently in [the digit-threshold note](https://github.com/eliottcassidy2000/math/blob/c18ebd61fddbe3f424506e4221a71ebd0a396ced/research/littlewood-krawtchouk-two-probe-all-digit-thresholds.md), which also treats the one-probe boundary threshold p−1. The scalar digit reconstruction above uses signed coefficient values rather than zero/nonzero reports.
