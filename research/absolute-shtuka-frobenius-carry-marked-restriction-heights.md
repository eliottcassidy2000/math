# Marked restriction across Frobenius carry truncations

The carry staircase gives not only the Smith types but the exact filtration of the distinguished new direction in every restriction map. Work over R=Z_p, write q=p^a and F_a=((1+X)^q−1)/X. Put G_N=R[X]/(F_a,X^N) and let g be the class of X^N in G_(N+1). The kernel of G_(N+1)→G_N is Rg≅R/(p^a). Indeed the top relation X·g=0 implies F_a·g=qg; conversely if cX^N agrees with F_a f mod X^(N+1), then the first N coefficients force f_0=…=f_(N−1)=0 since the constant coefficient of F_a is q≠0. Thus c lies in qR.

Define the height of an element as the largest s for which it lies in p^s G_(N+1). For N≥p^a−1 the heights of g,pg,…,p^(a−1)g are, in ascending order,

    H_i=floor((N−(p^(i−1)−1))/((p−1)p^(i−1))) + a−i,   i=1,…,a.

In particular for 81, going from N=80 to 81, those heights are 1,5,15,43. The fourth read is not a fourth free sign: it is a prescribed power of 3 of the same marked generator carried from the first read.

Proof: reduce the surjection mod p^s. Its kernel is (Rg+p^sG_(N+1))/p^sG_(N+1). Its length is the difference of the two truncated Smith lengths, since Rg maps onto this kernel. On advancing N by one, exactly one exponent in each cyclotomic layer i advances from H_i to H_i+1, including at a change of quotient digit. Thus the kernel length is the number of H_i strictly smaller than s. The element p^j g lies in p^sG_(N+1) iff j is at least that count, which yields the formula. This reads a marked map, not just the coincidence of two abstract group lists.

All smaller truncations can likewise be read by this same difference-of-lengths rule using the [full shallow carry calculation](https://github.com/eliottcassidy2000/math/blob/64fed5d171aa4b8cc37f9f6cca6feb5c1defb0d8/research/absolute-shtuka-shallow-dyadic-twisted-seam-smith.md). In the shared peeling range N+1≤(p−1)p^(a−1), the height list is obtained by prepending 0 to the previous tower’s list and shifting each older height up by one: the padded N+1 slot list and N slot list each acquire one, so the truncated length difference at s≥1 is exactly 1 plus the shorter tower's difference at s−1.

This answers a restriction-map test suggested by the [lens-space comparison](https://github.com/eliottcassidy2000/math/blob/fd08b9691d7d6f4707b37b0c9e4a22e2a950e8ba/research/weil-absolute-shtuka-carry-smith-is-classical-lens-space-k-theory.md) for a single adjunction. It does not identify a simultaneous normal form for all restriction maps, nor does it compare different primes.

## Actual power maps on the marked direction

Keep the original ring A_(N+1)=R[X]/(X^(N+2),(1+X)^q−1), rather than dividing its relation by X and calling the result an unmarked ring. The ring endomorphisms ψ_k(X)=(1+X)^k−1 for positive k preserve both ideals and satisfy ψ_lψ_k=ψ_(kl). Under the R-module identification G_(N+1) with the augmentation ideal of A_(N+1) by multiplication by X, the actual action is

    f(X) ↦ (ψ_k(X)/X) f(ψ_k(X)).

The front factor cannot be dropped. The one-step kernel mark g=X^N in G_(N+1) corresponds to X^(N+1) in A_(N+1). Its eigenvalue is therefore k^(N+1) modulo p^a, not k^N. A prime-to-p power preserves the full height list; a k divisible by p sends p^j g to zero once j+(N+1)v_p(k)≥a and otherwise carries it to the height at index j+(N+1)v_p(k) (index starting at zero). In particular the local ψ_p kills this same-cut kernel as soon as N+1≥a. Mod p, ψ_(p^b) sends an augmentation degree d to degree p^b d, unless it runs off the truncation. This is the same indexing direction as the j/q filtration comparison in [Lean M46227, w332929 and w804265](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-zeros/src/P/M46227.lean#L34-L55), not an identification with its hypotheses or an arithmetic comparison between places. A faithful comparison at reduced characteristic must move the chart as well as the class; same-cut equivariance cannot retain this new mark.
