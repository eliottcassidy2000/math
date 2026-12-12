# Reconstructing the Lucas cycle from digit covariance

This is the cyclic counterpart of [Littlewood’s Fibonacci path reconstruction](https://github.com/eliottcassidy2000/math/commit/cf6c43b68110085654579579a91626a346f85d20). A uniform legal open Fibonacci tape has a single covariance channel across a cut. Closing the 0/1 guard into a cycle (as in the Lucas-sized zero fiber of the dyadic Gilbreath read) creates **two geometric channels and one constant mode**, not a general dense interaction.

For m≥3 put a positive activity a per selected digit and weight a legal cyclic word x by a^(sum x_i). Use the symmetric transfer matrix T=[[1,√a],[√a,0]], with eigenvalues λ_+>0 and λ_-<0, and let r=λ_-/λ_+∈(−1,0). In an orthonormal eigenbasis let the mask D=diag(0,1) have diagonal d_+,d_- and off-diagonal e. Write u=r^m. The two-point normalized trace gives, for cyclic offset k=0,…,m−1,

    Cov(X_i,X_(i+k)) = A(r^k+r^(m−k))+B,
    A=e²/(1+u),
    B=u(d_+−d_-)²/(1+u)².

Indeed E X=(d_++u d_-)/(1+u) and the diagonal part of E X_i X_(i+k) is (d_+²+u d_-²)/(1+u); its off-diagonal part is A(r^k+r^(m−k)). The difference of the diagonal part and (E X)² is B. This also holds at k=0 since D²=D. Both eigenspaces have nonzero occupied coordinate, and the occupied weights differ because the diagonal entries of T differ, so A>0 and B≠0.

## Precision reveals the two neighbors

Let S be the cyclic shift and L=(1+r²)I−r(S+S^T). Direct multiplication kills the geometric covariance off the diagonal:

    L G = (1−r²)(1−r^m) I,
    G_ij=r^k+r^(m−k),    k=j−i mod m.

The full covariance is A G+B J, with J the all-ones matrix. Thus its inverse is L/[A(1−r²)(1−r^m)] plus a multiple of J; adding B J changes only the constant mode. Invertibility also follows directly since the law gives positive mass to the empty set and every singleton. For m≥4, the off-diagonal precision entries take exactly two values; the larger one occurs precisely on cycle edges, since −r>0. This recovers the original order up to dihedral relabeling, with no need to know the activity in advance. At m=3 the cycle is the complete triangle.

## What a two-sided join carries

Across a split into two consecutive blocks (each of length at least three), choose indices so i<j for every across-pair. The cross covariance is a sum of three rank-one matrices from r^(j−i), r^(m−j+i), and 1. It has rank exactly three: on either block the columns r^i,r^(−i),1 are independent, as is seen on three consecutive sites, and all three coefficients are nonzero. Subtract the constant term and the rank falls to two exactly. The third direction is global and has sign (−1)^m, while the two geometric directions are the two ways around the circle. In particular the 47-element Lucas zero fiber at h=8 has covariance rank three across 4|4, instead of the single channel of the 55-element open Fibonacci block. This is a finite relational theorem about the guarded tape; it does not establish a prime-gap claim.
