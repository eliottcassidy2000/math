# Pell blocks make the hexagonal alias and its isogeny distance exact

The [hexagonal packing limit](https://github.com/eliottcassidy2000/abstract-structures/commit/97c29877be06bf8db863387480b6f00e2a3256b5) shows that the paired one-link CRT collision can hide an asymptotically optimal shortest-vector gap, but only lower-bounds its isogeny degree. A Pell sequence gives the **exact** degree along a family reaching that packing limit. It uses coprime CRT blocks, with no requirement that either block be squarefree.

Set \(t_k+s_k\sqrt3=(1+\sqrt3)(2+\sqrt3)^k\), \(k\ge1\), and \(n_k=s_k t_k\), with \(n_0=1\). Thus \(t_k^2-3s_k^2=-2\), and the two blocks are odd and coprime. Use the [two-period slopes](https://github.com/eliottcassidy2000/math/commit/f3d24b09117bb0382d34774a7774075392e90ed5) \(1\) and
\[
        f_k=2n_k-3s_k^2+1=(n_k+n_{k-1})/4.
\]
The congruences \(f_k\equiv1\bmod s_k\) and \(f_k\equiv-1\bmod t_k\) follow from the Pell equation. The sign intertwiners work for each coefficient prime on the full power of that prime in either coprime block, so the original paired and linked-edge comparisons still hold. The exact squared shortest lengths are \(2\) and \(2s_k^2-1\), using the known formula \(\min(2s_k^2,(s_k^2+t_k^2)/2)\). The latter divided by \(n_k\) tends to \(2/\sqrt3\).

**Claim.** The minimum isogeny degree between the surfaces is exactly \(f_k^2\). In particular, divided by \(n_k^2\), it tends to \((2-\sqrt3)^2\). For block pairs \((3,5),(11,19),(41,71)\), the minimal products before squaring are \(4,56,780\).

## A palindromic continued fraction proves the minimum

Write \(s=s_k,t=t_k,n=n_k,f=f_k\). The exact isogeny formula minimizes \(|ab|^2\) with \(a,b\ne0\) and \(b\equiv fa\bmod n\). The candidate \((1,f)\) gives \(|ab|=f<n/2\). For any minimizing pair take \(a>0\) and put \(b=fa-nh\). If \(a,h\) had a common factor, dividing it out would improve the product, so \(h/a\) is reduced. Then \(|f/n-h/a|=|ab|/(n a^2)<1/(2a^2)\), and the [continued-fraction criterion of Legendre](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.106.pdf) makes \(h/a\) a convergent. The familiar criterion also holds for the rational target here: one can perturb the target slightly to either side within the strict error interval, using the side where its canonical continued-fraction prefix is stable; the denominator \(a\le f<n\) prevents a convergent after that prefix.

The canonical expansion of \(f_k/n_k\) has numeral word
\[
          [0;3,(1,2)^{\,2k-2},1,3],
          \qquad L=4k-1
\]
where \(L\) counts the positive-index terms. To verify it without a table, let \(u_i\) be the sequence with \(u_0=1,u_1=4,u_{i+1}=4u_i-u_{i-1}\). The denominator recurrence for the displayed word, before the final 3, gives \(q_{2i}=u_i\) and \(q_{2i-1}=s_i\) (use \(q_0=1,q_1=3\) and pair the factors \(1,2\)). Since the word is a palindrome, the final numerator is \(q_{L-1}=u_{2k-1}\); its denominator is \(3u_{2k-1}+s_{2k-1}\). Both these integer sequences in \(k\) obey \(z_{k+1}=14z_k-z_{k-1}\). The Pell recurrence gives the same recurrence for \(n_k\) (add \(n_{k+1}+n_{k-1}=14 n_k\)), hence for \(f_k=(n_k+n_{k-1})/4\). The claimed expansion follows by matching \(k=1,2\) (\(f_1/n_1=4/15,\ f_2/n_2=56/209\)).

For the convergent of index \(i<L\), the determinant identity (or multiplying the two continuant blocks) gives \(|q_i f-n p_i|\) equal to the continuant of the tail after index \(i+1\). Palindromicity reverses that tail to the initial segment of length \(L-i-1\), so the product to minimize is
\[
                    q_i q_{L-i-1}.
\]
For even \(i=2a\) this is \(u_a u_{2k-1-a}\). Since \(u_i^2-u_{i-1}u_{i+1}=1\), the positive sequence is log-concave and these symmetric products are minimized at an endpoint, giving \(u_0u_{2k-1}=f\). For odd \(i=2a-1\) the product is \(s_a s_{2k-a}\). Here \(s_i^2-s_{i-1}s_{i+1}=-2\), so log-convexity minimizes it at \(a=k\). The minimum on the odd side is \(s_k^2>f\), because \(f=(n_k+n_{k-1})/4<n_k/2<s_k^2\). This proves the exact degree.

**Geometric reading.** In this family the sharp hidden packing ratio comes from the Pell slope, but the least isogeny is not generally given by the shortest Euclidean vector. The modular product minimizer is the endpoint \((1,f)\) of the palindromic continued fraction. This is a distinction between a length on the valuation graph and the degree of an integral map, not a global height theorem.
