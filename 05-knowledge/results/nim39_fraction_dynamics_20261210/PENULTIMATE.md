# One signed checksum gives the penultimate Collatz valuation count

**PROVED.** Put $N=2^h$, $k=h-2$, $h\ge2$. Let $T(2x)=x$, $T(2x+1)=3x+2$, let $m_k(a)$ count the odd inputs in the first $k$ steps, and let $Q_h(x)$ pack the first $h$ parity bits starting with $x\bmod2$ in the lowest bit. Write $T_v(h)$ for the number of ordered triples $(d,x,y)$ modulo $N$ with $v_2(d)=v$ and equal XOR derivatives at $x,y$. Then
$$
 S_k=\sum_{0\le a<2^k}(-1)^{m_k(a)+T^k(a)},\qquad
 T_{h-2}(h)=N^2+16S_k^2.
$$
For $h\ge4$ the excess over $N^2$ is exactly 64 times an odd square, hence is $64\bmod512$. Its normalized size is positive and $O(1/k)$. The signed square root is already the numerator of the two-state edit eigenvalue $\lambda_k=S_k/2^k$. This identity identifies its square with a directly counted plane-energy coordinate. [Two-state eigenvalue, denominator and section-limit bound](SECTION-LIMIT.md#every-two-state-shell-contributes-a-distinct-eigenvalue-tending-to-zero) · [Valuation census](RANDOM-TREE.md)

**Proof.** It suffices to count at $d=2^k$. The other direction $3\cdot2^k$ differs by the top bit, which $Q_h$ commutes with. The four inputs over a given low prefix $a<2^k$ have identical derivatives at $d$. Their toggles by $d$ exchange the two endpoints, and their top-bit translates toggle the same bit in both outputs. The two top relative output bits at the canonical endpoints $a,a+2^k$ are $b,b+3^m\bmod4$, with $b=T^k(a)$, $m=m_k(a)$, since $Q_2$ is the identity. Their XOR is 1 if $b+m$ is even and 3 otherwise. If $c$ prefixes give relative output 1, then $S_k=2c-2^k$ and both directions contribute together
$$
 2\big((4c)^2+(4(2^k-c))^2\big)=N^2+16S_k^2.
$$
For $k\ge2$ the cited denominator theorem gives $S_k\equiv2\bmod4$. The canonical-prefix joint law of $m_k(a),T^k(a)\bmod2$ is within $O(k^{-1/2})$ in total variation of independent binomial and fair-bit coordinates. Applying the displayed sign test gives $|S_k|/2^k=O(k^{-1/2})$, and the relative excess is precisely its square.

**Walsh sign and reproduction.** With the unnormalized convention
$$
 \widehat Q_j(u,v)=\sum_{x<2^j}(-1)^{u\cdot x+v\cdot Q_j(x)}
$$
and binary dot products, $2S_k=\widehat Q_{k+1}(2^k,2^{k+1}-1)$. On $x<2^k$ the input sign is positive and the output parity is $m_k(x)+T^k(x)\bmod2$. Translation of $x$ by the top bit flips both signs. Thus one linear pass through a parity table suffices.

| Width $h$ | Signed $S_{h-2}$ | $T_{h-2}(h)-2^{2h}$ | $T_{h-2}(h)$ |
|---:|---:|---:|---:|
| 22 | 50 | 40,000 | 17,592,186,084,416 |
| 23 | 706 | 7,974,976 | 70,368,752,152,640 |
| 24 | 1,334 | 28,472,896 | 281,475,005,183,552 |

**FINITE-EXACT.** The width-23 checksum was computed before the full width-23 Metal census completed. Width 24 predicts this coordinate independently of any full census. The following standard-library Python replay computes each row in $O(2^h)$ arithmetic operations and $O(2^h)$ words.

```python
from array import array

q = array("I", [0])
for j in range(1, 24):
    half = len(q)
    nxt = array("I", [0]) * (2 * half)
    for x in range(half):
        nxt[2*x] = 2*q[x]
        nxt[2*x+1] = 1 + 2*q[(3*x+2) & (half-1)]
    q = nxt
    if j >= 21:
        h = j + 1
        signed = sum(1 - 2*(q[x].bit_count() & 1) for x in range(half))
        excess = 16*signed**2
        print(h, signed, excess, 2**(2*h) + excess)
```

**The same gap persists in finer shells.** Fix $v\ge0$ and let $t=h-v\ge2$. The shell edit matrix $B_{v,t}$ has one row and column per odd label modulo $2^t$. Its entry is the probability of a given relative output label under a uniform raw address and fixed input label. Directly summing the squared row probabilities gives $T_v(h)/N^2=\|B_{v,t}\|_{\rm F}^2$. Functions depending on the label modulo 4 form an invariant two-dimensional subspace by dyadic compatibility. The constant and the normalized sign distinguishing $1,3\bmod4$ have eigenvalues $1,\lambda_v$ there. Extending those two orthonormal tests to a basis proves $T_v(h)/N^2\ge1+\lambda_v^2$, with equality at $t=2$.

At the opposite end of this estimate the section bound gives $\|B_{v,t}-\Pi_t\|_{\rm op}\ll2^t/\sqrt v$ for $v\ge1$, where $\Pi_t$ averages all $2^{t-1}$ labels. Double stochasticity gives $\|B_{v,t}\|_{\rm F}^2-1=\|B_{v,t}-\Pi_t\|_{\rm F}^2\ll 8^t/v$. In particular the combined normalized excess above the $N^2$ floor over the last $r<h$ valuations is $O(8^r/(h-r))$. It tends to zero for $r\le(1/3-\epsilon)\log_2 h$ at fixed $0<\epsilon<1/3$. [Uniform edit-shell operator estimate](SECTION-LIMIT.md)

Combining the finite-section energy exponent with the same mixing theorem increases the admissible coefficient to 0.41. [Growing band of high differences](RANDOM-TREE.md#a-growing-band-of-high-differences-contributes-its-minimum-energy)
