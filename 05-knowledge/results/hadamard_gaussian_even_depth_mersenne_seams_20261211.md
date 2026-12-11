# Exact dyadic depth and the Mersenne seam

At rank r=2^a retain the depth-one read. Let f=2^j (j>=1) be a tame root order, M=r/f=2^b, and K the depth cutoff. The Gaussian seam at a primitive f-th root in odd characteristic p is read by binomial(M,s/f) when f divides s, and vanishes exactly when f does not divide s. This is Kaczynski's tame-root reduction.

Here is a cutoff-exact test for whether *all deeper dyadic reads together* can replace the depth of exact valuation j. Write T=min(floor(K/f),M-1); a deeper dyadic read has s/f even. For each odd prime p, make the multiset with m_i copies of p^i, where M=sum m_i p^i. Let u_p be the sum of its two smallest entries (so u_p is undefined if there are fewer than two). Then a deeper read clears characteristic p iff u_p exists, u_p<M and u_p<=T. In the binary-rank setting M is even and prime to p, so there are at least two entries and the first is 1. Thus
\[
u_p=\begin{cases}
2,&M\not\equiv 1\pmod p,\\
1+p^{v_p(M-1)},&M\equiv1\pmod p.
\end{cases}
\]
This tests all characteristics in a whole lower-valuation replacement at once. In particular, for T>=2 only the prime powers in M-1 matter. If none equals M-1 itself, the depth threshold for replacing exact valuation j, with potentially many reads, is f times one plus the largest prime-power divisor from the prime factorization of M-1. If some u_p=M there is no such threshold below r.

Proof. By expanding (1+x)^M over F_p as the product of (1+x^{p^i})^{m_i}, a binomial coefficient is a unit iff its base-p digit packet is a submultiset of the displayed multiset. All entries are odd. A positive even sum therefore uses at least two entries, and the smallest even sum is exactly the sum of the smallest two. It is admissible iff it is below M (so not the full packet) and within cutoff. The formula for the second entry follows by reading the trailing zeroes in M-1.

## Once every deeper read is available

For b>=2 the exact unrestricted integer gcd is
\[
\gcd_{1\le k<M/2}\binom M{2k}
=\begin{cases}
2(M-1),&M-1\text{ is prime},\\
2,&\text{otherwise}.
\end{cases}
\]
The odd part follows from the previous criterion: a surviving odd p requires M-1=p^h. For h even, p^h+1 is 2 mod 8, impossible for M>=4 (including M=4). For h odd greater than one, factor p^h+1 by p+1; the other factor is odd and greater than one. Thus h=1. For p=M-1 the factorial numerator in binomial(M,k) has exactly one p and the denominator none for every 2<=k<=M-2. At 2, the digit borrow count gives v_2(binomial(2^b,k))=b-v_2(k), minimized at k=M/2. Symmetry binomial(M,k)=binomial(M,M-k) means the same unrestricted gcd is already attained by allowing even k up to M/2.

Consequently a known Mersenne prime M-1 forces **some** retained depth with exact 2-adic valuation j, even among arbitrary depths. Different forced j need different depths. Conversely, if M-1 is composite and the cutoff includes f times the stated threshold, the whole deeper bank clears every odd-characteristic seam at that order. This converse does not say one deeper depth suffices, nor that all root orders can be covered by a smaller bank simultaneously.

Examples: at M=16, the characteristic-3 threshold is 4 and the characteristic-5 threshold is 6, making the roles of depths 10 and 12 at f=2 distinct. At M=64, the exceptional Zsigmondy value 63=9*7 gives thresholds 10 and 8 and hence a joint threshold of 10. The absence of a new prime at 63 does not erase the second 3-adic digit: it is exactly what makes 10, rather than 8, the limiting depth.
