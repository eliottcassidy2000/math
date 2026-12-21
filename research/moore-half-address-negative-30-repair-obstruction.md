# The −8 half-address leg cannot repair with 29 even sites

This extends [Hadamard's lower bound of 29](https://github.com/eliottcassidy2000/math/blob/5954c8dd1833387855b48ef31ea34e2dc191d106/research/hadamard-moore-half-address-parity-lift.md) and the [positive-leg exclusion of 28](https://github.com/eliottcassidy2000/math/blob/0aa2aabf5a9d7c461eb26f82bfeab7069e376785/research/moore-half-address-plus7-29-repair-obstruction.md). All statements are conditional on a Moore-57 graph and a weight58 binary −8 eigenword.

The odd set S is independent of size58. Every nonadjacent pair of marks has a unique exterior pair vertex T, and all other vertices lie in Z. A T vertex sees 28 pair vertices (pair labels avoiding its own two marks, and disjoint among themselves); a Z vertex sees 29 pair vertices whose labels form a perfect matching of S. A repair at T also sees its two S marks, while a repair at Z sees none.

Suppose R consists of exactly 29 added even sites and let t=|R∩T|. At every S mark the mod-four eigen-equation requires an even number of repair neighbors. Since only T repairs see S, the graph of repaired T pair labels on S has even degrees. Thus the number C_S of unordered pairs of distinct repairs sharing an S neighbor satisfies

    C_S = sum_(s∈S) binom(deg_R(s),2) >= sum_(s∈S) deg_R(s)/2 = t.

Each Z repair has 28 neighbors in Z, and each T repair has 27 in Z (degree57 minus 2 and 28). The −8 eigen-equation at each Z vertex requires its number d_z of repair neighbors to be even, whether or not it is itself repaired. Therefore its repair-pair count C_Z obeys

    C_Z = sum_(z∈Z) binom(d_z,2) >= (28*29−t)/2 = 406−t/2.

Any repair pair has at most one common neighbor, so C_S+C_Z <= binom(29,2)=406. Combining gives t=0 and equality everywhere. Moreover there are no adjacent repair pairs and no common neighbors among repairs in T; every T sees at most one repair. Therefore all 29 repairs lie in Z, and their 29 perfect matchings on S have no repeated pair label.

At T the −8 eigen-equation requires exactly an odd number of repair neighbors for each same-sign pair of S, and an even number for each opposite-sign pair. Since every T sees at most one repair, the 29 disjoint matchings must partition exactly the defective same-sign pairs. With a,b the two sign shore sizes, every repair matching is internal to the shores (no cross pair permitted), so both a,b are even. Every defective label is used exactly once, hence

    binom(a,2)+binom(b,2) = 29*29 = 841.

Writing a=29+k, b=29−k gives 812+k²=841, so k²=29, impossible.

Thus R=29 cannot occur. The negative leg needs at least **30** additional even sites, total support at least88 mod4. Unlike the positive-rung count, the negative result uses zero even-site diagonal contribution: the Z parity remains even even if repaired. The 88 is a rigorous conditional support lower bound for weight58 shadows, not a demonstrated minimum or a general Moore nonexistence claim.
