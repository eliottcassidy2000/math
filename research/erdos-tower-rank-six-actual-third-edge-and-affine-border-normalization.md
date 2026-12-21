# True third matching and a nine-type normalization for rank-six probe search

For the [two-border criterion](https://github.com/eliottcassidy2000/math/blob/main/research/lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md), write the tensor as \(T(v,x,y)\) on three six-dimensional binary legs \(V,X,Y\). Let \(k:V\to X\) and \(\ell:V\to Y\) be the two null partners, extended by zero. Passing the borders makes both permutations. The **actual** third matching \(m:X\to Y\) comes from \(T(-,x,y)=0\). Fixing any nonzero \(x\), the resulting contraction has right/left nullity one since its null space in \(V\) consists exactly of \(0,k^{-1}(x)\); the analogous statement at fixed \(y\) follows from \(\ell\). Thus \(m\) is a permutation too.

It is not valid to replace \(m\) by \(\ell\circ k^{-1}\) in a leg-symmetry argument. In fact, for a passing pencil the replacement **cannot** hold on every address. The [degree cancellation](https://github.com/eliottcassidy2000/math/blob/cacbcd8fa3273e5556c62f05176aa6dca9723a99/research/cauchy-tower-rank-six-seven-probe-null-permutation-degrees.md) applies to that *relative permutation*, not the intrinsic third edge.

## Exact affine-border equivalence

Let \(C(v,x)\) be the right border pairing. It is nondegenerate, since \(C(v,k(v))=1\) for all \(v\ne0\) and the partners \(k(v)\) exhaust all nonzero inputs. Write \(D_y(v,x)=T(v,x,y)\), a bilinear matrix in the *other* slice chart. Then
$$
C(v,k(v))=1\text{ for all }v\ne0
\quad\Longleftrightarrow\quad
D_y+C\text{ is invertible for every }y\in Y .
$$
In one direction, evaluate at \(k(v)\): for any nonzero \(v\), \(D_y(v,-)+C(v,-)\) is nonzero. Conversely, if \(C(v,k(v))=0\), then \(C(v,-)\) belongs to the five-dimensional annihilator of \(k(v)\). That is exactly the image of \(y\mapsto T(v,-,y)\), so \(D_y+C\) is singular for some \(y\). The other border has an identical equivalence with the slice chart at fixed \(x\). Therefore asymmetric witness search can use two affine nonsingular translates rather than explicit null-partner equations.

Normalize \(C\) to the identity pairing. Its residual chart changes on the two legs are simultaneous similarities. Every nonzero \(D_y\) has rank five and no eigenvalue one. Furthermore if \(D_y,D_z\) commute for distinct nonzero \(y,z\), the latter preserves the one-dimensional kernel of the former. The scalar on that line cannot be one (since \(I+D_z\) is invertible), and cannot be zero (the kernels are distinct by the genuine matching). Consequently **every pair of distinct nonzero slices fails to commute** in this border-normalized chart.

## A companion anchor: nine types always suffice

For each \(y\ne0\), let \(a_y=\ell^{-1}(y)\) and \(x_y=m^{-1}(y)\) be the two nulls of its contraction. The coefficient of \(t\) in \(\det(D_y+tI)\) is \(\operatorname{tr}(\operatorname{adj}D_y)=C(a_y,x_y)\). As \(D_y\) is linear in six binary variables, the XOR of all its adjugates vanishes entrywise: each entry has degree at most five. The number of \(y\ne0\) with a simple zero eigenvalue is therefore even. There are 63 nonzero addresses, so at least one nonzero slice has zero eigenvalue of algebraic multiplicity at least two. In particular it cannot be true that \(x_y=k(a_y)\) for every \(y\): that would make all 63 coefficients equal one. This is a direct obstruction to identifying the actual edge with the relative one.

Choose such a slice as the first parameter basis vector. The zero primary block is one Jordan block (rank five). The remaining factors cannot contain \(t+1\). Hence the first slice can always be fixed, by similarity, to one of these **nine** rational canonical choices:

| Zero block size | Remaining part | Number |
|---|---|---:|
| 2 | irreducible degree four, or the two module types for the square of \(t^2+t+1\) | 5 |
| 3 | irreducible cubic | 2 |
| 4 | irreducible quadratic | 1 |
| 6 | none | 1 |

Zero block size five would leave a nonzero degree-one factor and is impossible. This gives a finite asymmetric normalization: choose one of nine fixed first slices, complete the other five, and test just \(D_y\) and \(I+D_y\) on this leg (plus the independent other border). It is separate from the five-anchor normalization; their normalizations cannot be assumed simultaneously.

## What remains of the cyclic test

If the three legs have a cyclic chart, their intrinsic zero partners are \(k,\ell=k^{-1},m=k\) in that chart. The known adjugate argument therefore gives \(\deg(k^2)\le4\), not \(\deg(k)\le4\). Its degree-five edge condition remains intact. Also \(k^3\ne I\), since otherwise the relative permutation would equal the genuine one, just excluded. Equivalently a cyclic candidate must have a cycle of length other than one or three in its null-partner permutation.

The argument does not produce or rule out a cyclic-only witness. It does not reopen the independent transposition exclusion or provide a nontrivial twisted lift. In the absence of a leg-preserving kernel, a lift of a three-cycle has cube the identity and its coordinate twist disappears by transporting a basis. The unrestricted existence and automorphism-tower recurrence remain open.
