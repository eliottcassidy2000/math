# The uniform-driver reset constant in the bounded fold model

Take independent drivers uniform on \(\{0,1,\ldots,C\}\). Start with any nontrivial step-two interval inside \([0,C]\) of width \(2k\). If \(T\) is the first singleton time, its full law depends on the interval only through \(k\). In particular
\[
\mathbb E T=(C+1)\tau_k,\qquad
\tau_k\uparrow\tau_\infty,\qquad
1.83619189964<\tau_\infty<1.83619856630.
\]
Thus the maximal mean in the bounded box is asymptotic to about \(1.8362\,C\) as \(C\) grows. This is an iid benchmark; it does not assume independent prime gaps, and it is a different scaling from fair draws on the two-letter alphabet \(\{C-1,C\}\) in the [adjacent-driver benchmark](https://github.com/eliottcassidy2000/math/commit/ebdf5de61e9a119e14ee3d3337b05e2db376ea3d).

## Exact one-dimensional chain

Write the current interval as \(a,a+2,\ldots,a+2k\). The whole range \([0,C]\) is preserved by the allowed folds. Drivers outside the open hull preserve width. A driver \(a+j\), with \(1\le j\le2k-1\), decreases \(k\) by \(\lceil\min(j,2k-j)/2\rceil\): it produces lowest height \(j\bmod2\) and highest height \(\max(j,2k-j)\). Each such driver has probability \(1/(C+1)\), independently of \(a\). Thus the chain has holding probability \(1-(2k-1)/(C+1)\) and the prescribed downward transitions. Its waiting time in each visited state is geometric with success probability \((2k-1)/(C+1)\). State \(1\) is always visited before zero, since no transition from \(k\ge2\) can jump directly to zero.

Put \(\tau_0=0\), \(m=\lfloor k/2\rfloor\), and \(c_k=3\) for even \(k\), \(1\) for odd \(k\). Grouping the downward transition multiplicities yields
\[
(2k-1)\tau_k=1+4\sum_{i=m+1}^{k-1}\tau_i+c_k\tau_m.
\]
If desired, replacing the expectations by the hitting-time generating functions gives the full distribution by the same triangular recursion. For fixed \(C,k\), the exponential tail rate is exactly \(C/(C+1)\): the transient transition matrix is triangular with distinct diagonal entries, the largest is at state 1, and the independent final geometric waiting time provides a matching lower exponent.

## Monotone convergence and a rigorously checked constant

Let \(d_{k+1}=\tau_{k+1}-\tau_k\). Subtract adjacent recurrences:
\[
(2k+1)d_{k+1}=
\begin{cases}
2(\tau_k-\tau_m), & k=2m,\\
(\tau_k-\tau_m)+(\tau_k-\tau_{m+1}), & k=2m+1.
\end{cases}
\]
Hence all increments are nonnegative. In fact \(d_i\le2/[i(i+1)]\). The base \(d_1=1\) is exact. For even \(k\), telescope the bound on increments to obtain \(2(\tau_k-\tau_m)\le4(1/(m+1)-1/(k+1))\), which is at most \((2k+1)2/[(k+1)(k+2)]\). For odd \(k\), the corresponding numerator is at most \(4/(k+3)\), again at most \((2k+1)2/[(k+1)(k+2)]\) because \(4/(k+3)\le1\). Thus \(0\le\tau_\infty-\tau_k\le2/(k+1)\) and the limit is numerically certifiable.

The following uses exact integers and floors each evaluation. Since the weights of preceding values sum to one, the accumulated underestimate through step \(n\) is at most \(n/S\).

    const n=300000, S=10n**18n, A=[0n], P=[0n];
    for(let k=1;k<=n;k++){
      const m=k>>1;
      const t=(S+4n*(P[k-1]-P[m])+(k%2?1n:3n)*A[m])/BigInt(2*k-1);
      A.push(t); P.push(P[k-1]+t);
    }
    if(A[n]!==1836191899646668769n) throw Error("certificate");

Together with the tail bound this proves the displayed enclosure. The corresponding tight leading expectation is independent of the entrance parity once the box condition holds. Outside \([0,C]\), the [random-driver renewal analysis](https://github.com/eliottcassidy2000/math/commit/e14f73c59b9aa0efcd9a18f4188e48e870) treats travel and bounded absorption separately; the calculation here only prices the latter, after the entire uncertainty interval is inside this box.

Method draws: the [reachability-lattice Möbius calculation](../05-knowledge/results/tournament-refinement-mobius-three-cycle.md) suggested subtracting consecutive recurrences to expose the invariants obscured by the raw sum; the [quartic sieve density](erdos-straus-rational-sieve-exact-euler-density.md) suggested retaining the true multiplicities to evaluate a limiting coefficient; the [physical capped-reset count](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a) supplies the exact interval-fold carrier. These are analogies and finite-model ingredients, not estimates on prime sequences.
