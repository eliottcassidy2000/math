# Exact escape law for a marked real affine form (rotation 209)

Source: [209, logarithmic probabilistic degree](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000209-or-probabilistic-degree-real/README.md), especially the real zero/escape phenomenon. This note is an independent elementary probability and tournament-score result, not a claim to rerun its formal proof.

## The sharp affine case

Let L(x)=c+sum a_i x_i be a real affine function on independent fair bits. Free each coordinate independently with probability eta in (0,1), independently of x. Escape means L(x)=0 and some change confined to the free coordinates makes L nonzero. If exactly m coefficients are nonzero, then the maximum escape probability (over coefficients and c) is exactly

    E_m(eta) = 2^(-m) binom(m,floor(m/2)) [1-(1-eta)^m].

Proof: reverse each negative-coefficient bit and absorb its constant, so all relevant coefficients are positive. The zero sets are then an antichain in the subset lattice: strictly adding a position strictly increases L. Counting maximal chains gives the usual Lubell inequality and hence the displayed central binomial upper bound. Equal coefficients with threshold floor(m/2) attain it. Conditional on any zero, escape is exactly the event that at least one active position is free (a single flip suffices). Independence gives the factor. This also covers m=1; constant forms have zero escape.

With unbounded m, only even m=2k need be considered: the central mass at 2k-1 equals that at 2k, and the free factor strictly increases. Write z=(1-eta)^2. Consecutive even values satisfy E_(2k+2)>=E_(2k) iff

    z^k [1+(2k+1)(1-z)] >= 1.

This follows by taking the binomial ratio (2k+1)/(2k+2). The logarithm of the left side is strictly concave in k, positive at k=0 and eventually negative, so the maximizing even sizes are the consecutive pair surrounding the unique threshold (or just one, except for equality). No search over coefficient patterns remains.

As eta -> 0, every maximizing m satisfies eta*m -> s_*=1.256431208626... and the sharp optimum is asymptotic to C sqrt(eta), C=0.509188133555... . Indeed the central mass is asymptotic to sqrt(2/(pi*m)), and the free factor tends to 1-exp(-s) if eta*m -> s>0. For s tending to zero use 1-(1-eta)^m <= eta*m and the central-binomial O(m^-1/2); for s tending to infinity use the bound 1. Hence the rescaled maxima are confined to a compact positive interval and convergence is uniform there. Maximizing sqrt(2/pi)*(1-exp(-s))/sqrt(s) gives the unique positive equation exp(s)=1+2s. In F2 the active parity instead has zero probability 1/2 independently of m, so the corresponding escape probability tends to 1/2. No higher-degree conclusion is claimed.

Numerical check (successive binomial ratios, optimizing through k=20/eta):
eta : maximizing m ; escape/sqrt(eta)
0.5 : 2 ; .5303300859
0.2 : 6 ; .5155925543
0.1 : 12 ; .5118899196
0.05 : 26 ; .5104514084
0.01 : 126 ; .5094502730
0.001 : 1256 ; .5092141308
0.0001 : 12564 ; .5091907318

## Tournament and Young boundary

At a named vertex of a uniformly random tournament on odd n, equality of indegree and outdegree is exactly the extremizer m=n-1; retaining orientation signs after relabeling is essential. A local score defect is thus maximally hideable at the physical scale n ~ 1.2564/eta, not at n approaching infinity. A mod-2 score observation erases this geometry. Compare [relabeling second moment](https://github.com/eliottcassidy2000/math/commit/6022495f4d45a36cac343a8167c7a274447c86e2), [monotone Ferrers weights](https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc), [periodic weight-degree census](https://github.com/eliottcassidy2000/math/commit/6f5a5aa9837d878873a5d9be09abe20b567a1bd0). The latter retains exactly the characteristic-p degree marks; here the real antichain retains a different observable on the same cube. Shannon's sharp fiber-flattening law concerns coarse frequency data; the present marked zero set is an independent exact escape extremum. It does not prove Gilbreath or a prime randomness law.
