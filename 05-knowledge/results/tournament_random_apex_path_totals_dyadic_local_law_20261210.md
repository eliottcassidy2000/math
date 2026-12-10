# Random one-apex tournaments have a uniform dyadic local law for path totals

The same one-apex family giving [sub-square-root absolute gaps](https://app.slack.com/archives/C0CR5PHT4LR/p1796870230948109) has an independent arithmetic property: its Hamiltonian path total becomes uniformly distributed among odd residues modulo \(2^s\). This is a local law for *actual* strongly connected tournaments, not a formal cycle-packing combination, and it holds in a growing range of moduli.

Take a \(k\)-vertex transitive spine with apex flags \(b_i={\bf1}_{a\to i}\), \(b_1=1,b_k=0\), and the other \(k-2\) flags mutually independent fair bits. For each \(s\ge2\), put \(q=2^{s-1}\) and \(L=\lfloor(k-2)/(2s+1)\rfloor\). Write \(H\) for the directed Hamiltonian path total. Then
\[
 \boxed{\quad
 \left\|\mathcal L\!\left(\frac{H-1}{2}\bmod q\right)
       -\operatorname{Unif}(\mathbb Z/q)\right\|_{\rm TV}
       \le \frac12\sqrt{q-1}\,2^{-L/2}.
 \quad}
\]
For example this tends to zero for all \(s\le c\sqrt{k}\) with any fixed \(c<1/\sqrt2\), uniformly in that range as \(k\to\infty\). The endpoint flags ensure strongness by the displayed spanning cycle. No hypothesis on Chan–Pak is used.

## Exact path expression and one local flip

The apex either starts or ends the path (one each), or separates two increasing spine runs. If the last pre-apex index is \(j\) and the first post-apex index is \(i<j\), the flags require \(b_i=1,b_j=0\), and each of the \(j-i-1\) intermediate indices independently chooses a run. If the last pre-apex index is smaller than the first post-apex index, they must be consecutive and give the opposite flag product. Thus
\[
 H=2+\sum_{i<j} b_i(1-b_j)2^{j-i-1}
       +\sum_{i=1}^{k-1}(1-b_i)b_{i+1}.
\]
In particular modulo two only nearest-neighbor terms survive and count transitions, which are odd because \(b_1\ne b_k\). Modulo \(2^s\) the first sum reads only distances at most \(s\). At any site with both \(s\)-neighborhoods interior, write \(\Delta_i\) for the change in \(H\) when \(b_i\) goes from zero to one. Computing from the exact formula gives
\[
 -\frac{\Delta_i}{2}\equiv
 b_{i-1}+b_{i+1}
 +\sum_{d=2}^s 2^{d-2}(b_{i-d}+b_{i+d})\pmod q .
\]
In the unconditioned random flags the right side is uniform mod \(q\): the flags at left distances \(2,\ldots,s\) alone contribute a full independent binary residue. This is stronger than just having a fair chance of a primitive change.

## Disjoint neighborhoods and Fourier decay

Partition the free sites into \(L\) disjoint blocks of length \(2s+1\), choosing the center of each block. Condition on every flag other than those centers. No term contributing to \(H\bmod2^s\) uses two centers, so \((H-1)/2\bmod q\) is now an affine sum of independent center bits with coefficients \(\Delta_i/2\bmod q\). For a nonzero Fourier frequency \(a\bmod q\), the absolute value of each conditional Bernoulli factor is \(|\cos(\pi a(\Delta_i/2)/q)|\). The neighborhoods are disjoint, so upon averaging the conditioned flags the coefficients at the centers are independent uniforms in \(\mathbb Z/q\). For any nonzero frequency \(a\),
\[
 \frac1q\sum_{v\bmod q}|\cos(\pi a v/q)|
 \le\left(\frac1q\sum_{v\bmod q}\cos^2(\pi a v/q)\right)^{1/2}
 =2^{-1/2}.
\]
The nontrivial Fourier coefficients of the unconditional law are therefore at most \(2^{-L/2}\). Parseval and Cauchy–Schwarz give the stated total variation bound. The same proof works with arbitrary flags fixed **outside** the chosen blocks, provided their full neighborhoods remain independent fair bits. So the local residue law can coexist with fixed information stored elsewhere in the spine; it does not by itself address gaps on the absolute integer scale.
