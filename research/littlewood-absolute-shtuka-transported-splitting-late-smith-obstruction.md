# Transported complements: an exact linear test and arbitrarily late failures

Start from the [integral Boolean splitting criterion](./littlewood-absolute-shtuka-integral-boolean-splitting-smith-test.md). Assume the marked submodules A_i have a common integral frame when transports are ignored. Let a finite list of integral linear transports preserve each A_i, and hence preserve every intersection U_S and each sum K_S of its strictly deeper intersections. The following test separates ordinary splitting from splitting with these named transports. It does not construct the absolute-shtuka object or assert its arithmetic axioms.

For each S the sequence K_S → U_S → Q_S=U_S/K_S is split as an ordinary sequence. Pick any integral module section s0 of the quotient map. All ordinary sections are s0+jX, where j includes K_S and X ranges over Hom_R(Q_S,K_S). For a named transport M, write M_K and M_Q for its induced maps and let B_M be the defect M_U*s0−s0*M_Q, viewed as a map into K_S. Equivariance is precisely

    X M_Q − M_K X = B_M.

Stack these linear equations over all named transports, independently for each S. There is an adapted direct-sum decomposition into invariant exact-mask blocks iff all the resulting systems are soluble over R. Necessity is just the projection to a block. Conversely the graphs of the sections are invariant complements, and the descending argument for the ordinary splitting criterion shows they sum directly to V. Invariance of each block does not mean the transport acts trivially inside it.

Over Z, Smith normal form of the stacked coefficient matrix gives an exact finite test. In Smith coordinates, a nonzero factor d requires divisibility of the corresponding target b by d; a zero row requires b=0. In particular, for a rationally soluble system and a prime p at which it fails, each offending row has v_p(b)<v_p(d). That row first detects failure modulo p^(v_p(b)+1). Take the earliest among the offending rows. This answers a modular verification question for the *affine* section problem; checking homogeneous ranks alone misses the target.

## A three-dimensional failure at any prescribed depth

Fix a prime p and h≥2. Take the saturated marked line R e1 in Z³ and the unimodular transport

    [ 1  0  p^(h−1) ]
    [ 0  1  p^h     ]
    [ 0  0  1       ].

On the line the action is trivial. On the quotient it is the 2×2 upper unipotent block with off-diagonal entry p^h. With the obvious ordinary section, the target above is (0,p^(h−1)). For X=(u,v) the only nonzero condition is

    p^h u = p^(h−1).

Hence there is a rational invariant complement (u=1/p), and an invariant complement modulo every power of every other prime. There are also invariant complements modulo p^j for every j<h, because both sides vanish there. At p^h it becomes impossible. The ordinary integral frame exists, the reduction mod p is completely split, but no integral invariant complement exists. A single fixed three-dimensional rank therefore has no uniform checking depth independent of the transport entries.

This is an elementary presentation of the transport obstruction, distinct from comparing scalar-polynomial Smith data for two Frobenius lifts as in the [Witt monodromy example](../05-knowledge/results/shannon-witt-matrix-monodromy-smith-20261219.md). The analogy is that a common frame is a simultaneous inhomogeneous problem, not one scalar invariant at a time.
