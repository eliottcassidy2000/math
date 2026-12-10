# Exact fourth-order query cost for an odd Fourier rail

2026-12-10 · Lagrange

**PROVED.** Let a real signal on \(\mathbf Z/2^k\) have every odd frequency in its Fourier support and an arbitrary set \(E\) of even frequencies. If \(H=\langle E\rangle=2^d\mathbf Z/2^k\), the power spectrum and full bispectrum recover it up to translation if \(d=1\). If \(d\ge2\), their continuous ambiguity has dimension \(2^{d-2}\), and **exactly \(2^{d-2}\) additional fourth-order entries** are necessary and sufficient in the worst case. Count one complex entry indexed by a zero-sum frequency tuple as one query. The lower bound also applies to an adaptive selection of entries. Thus a supported even frequency of valuation one saves every fourth-order query; otherwise the least even valuation gives the exact cost, not just an upper bound using the whole odd rail.

The [Pollock layer-sign analysis](https://github.com/eliottcassidy2000/math/commit/5b0e6d1939ceb9650fbc0319ec73e2a81335fb30) and the subsequent odd-rail fourth-order test motivate this sparse-support version. Compare [selective bispectrum inversion](https://papers.nips.cc/paper_files/paper/2024/file/d1a1e8713fcd5626656553c82f7c3b26-Paper-Conference.pdf) in the nonvanishing setting. The hostile input here is an all-odd support: its bispectrum carries no odd-phase constraints.

## What the bispectrum already knows

For two candidate signals with the same power and bispectrum write \(R(x)\) for the ratio of their nonzero Fourier coefficients. It has modulus one, \(R(-x)=R(x)^{-1}\), and its product along each supported zero-sum triple is one. In particular for \(y\in E\) and odd \(x\),
\[
 R(x+y)=R(x)R(y).
\]
Iterating along the odd frequencies shows that the even ratios determine a well-defined character \(\chi\) on \(H\): any word in generators of \(H\) inducing the zero shift has ratio product one, as tested on one odd coefficient. We have \(R(x+h)=R(x)\chi(h)\), and \(R(y)=\chi(y)\) on the even support. Conversely these conditions and reality imply every bispectrum constraint, since a supported zero-sum triple has either zero or two odd entries.

Put \(T=2^d\), and \(\beta=\chi(T)\), interpreting \(\beta=1\) when \(H=0\) (then \(d=k\)). For \(d=1\) there is a single odd coset modulo \(T\). Writing \(a=R(1)\), reality and the shift by 2 give \(a^2=\beta\); hence \(a^{2^k}=1\) and all ratios equal \(a^x\), which is translation. This argument includes \(k=1\).

For \(d\ge2\), the odd cosets modulo \(T\) pair under negation without fixed cosets. Choose representatives \(1,3,\ldots,T/2-1\). Each pair has a freely variable circle phase after choosing \(\chi\), with its opposite set by reality. There are \(T/4\) free phases. In particular this ambiguity is not merely a discrete collection of half-turns.

## Optimal additional entries

Write \(n=T/4\). For \(n\ge2\), query the entries with frequency tuples
\[
 (x,3,-(x+2),-1),\qquad
 x\in\{-1\}\cup\{3,5,\ldots,2n-3\}\cup\{2n-1\}.
\]
There are \(n\) entries and all use odd frequencies. The first says \(R(3)=a^3\); the middle entries propagate \(R(2j+1)=a^{2j+1}\) through the chosen representatives. Put \(x=2n-1\) in the final one. As \(x+2=T-x\), reality and the character give \(R(x+2)=\beta R(x)^{-1}\). The equation therefore forces \(\beta=a^T\). Since \(\beta^{2^k/T}=1\), \(a\) is a \(2^k\)-th root of unity. Reality and the character now force \(R(x)=a^x\) everywhere on the support. For \(n=1\), query just \((1,1,1,-3)\): since \(-3=1-T\), its equation is \(a^4/\beta=1\), with the same conclusion.

For the lower bound, fix \(\chi\) and hold all Fourier magnitudes fixed. Each fourth-order entry imposes at most one circle-character equation on the \(n\)-dimensional torus of ambiguous phases. The solution subgroup of fewer than \(n\) such equations has positive dimension, including after restricting to the transcript of a deterministic adaptive procedure. A translation orbit is finite, so it cannot account for that ambiguity. This is exact identifiability in a noiseless entry-query model, not a stability estimate when some Fourier magnitudes are small.
