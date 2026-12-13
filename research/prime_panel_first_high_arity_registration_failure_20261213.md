# When safe proper panels first fail together: 2, 3, and larger primes

Extend the [binary high-arity obstruction](https://github.com/eliottcassidy2000/math/commit/09365f93fd8ef7e63ee3f3d266dcd9950b73db20) to scalar panels over a prime palette. A read is safe here if its law is uniform on an affine subspace. Fix r>=2 scalar reads of a uniform address in F_p^n, and require that every proper panel be safe while the full panel is not. The exact minimum number of addresses is

    p^(r+1) for p=2,
    p^r     for p=3,
    p^(r-1) for p>=5.

All scalar reads in the constructions can be realized as a fixed coordinate after independently registered address permutations.

## Why proper marginals must be uniform on the whole smaller cube

If some proper panel is supported on a proper affine subspace, there is a nonzero affine relation among its coordinates. Solve for one coordinate with a nonzero coefficient. The full panel is then obtained by adjoining that affine function to the remaining r-1 reads. Those reads have an affine-uniform law by hypothesis, hence the full panel also does. This contradiction shows that every (r-1)-marginal is uniform on the full cube. Thus n>=r-1.

## At the first conceivable size the problem is a Latin hypercube

At n=r-1, each (r-1)-tuple occurs exactly once. The support is the graph of a function f in r-1 input coordinates, bijective separately in each variable with the others fixed. For p>=5 take f=pi(x_1)+x_2+...+x_(r-1), where pi is a transposition on F_p. It is not affine: the transposition fixes p-2>1 elements but is not the identity. Every proper marginal is uniform and the full graph is not affine, proving optimality.

At p=3 every one-variable permutation is affine. Represent f by its unique reduced polynomial of degree at most two in each coordinate. Since every coordinate line is affine, the coefficient of its squared term vanishes identically (as a function, hence as a reduced polynomial), so f is multiaffine. Each single-coordinate slope is a multiaffine function of the others and never vanishes, because each line is a permutation. A nonconstant multiaffine function takes the value zero somewhere: fix directions until one nonconstant affine line remains, and solve it. Therefore every slope is constant and f is affine. The same argument works over F_2 at this size.

At n=r over F_3, take independent x_1,...,x_(r-1),z and output the first r-1 coordinates together with sum x_i + z^2. Omitting any x_i leaves a uniform last read, while omitting the last read leaves the free inputs. The joint support has cardinality 2*3^(r-1), not a power of 3. This is the first ternary failure.

## Why binary requires one further bit

At n=r over F_2, write c(x) for the number of addresses realizing x in F_2^r. Each (r-1)-marginal fiber has size 2, so c(x)+c(x+e_i)=2 for every i. Consequently c(x)=1+d*(-1)^(sum x_i) with d=-1,0,1. These laws are either uniform on the whole cube or uniform on a parity hyperplane, both safe. At n=r+1, use x_1,...,x_(r-1),u,v independently, and output sum x_i + uv as the last read. All proper marginals remain uniform and the two parity classes have different positive masses, so the full law is unsafe. This recovers the binary threshold.

Finally a balanced scalar read partitions the addresses into p fibers of the same size. Match each fiber bijectively to the corresponding coordinate fiber to realize it by address registration. Thus the distinction is about named panel gluing, not a restriction on the existence of individual registers. At three reads the thresholds are 16 binary addresses, 27 ternary addresses, and already 25 addresses at prime 5.
