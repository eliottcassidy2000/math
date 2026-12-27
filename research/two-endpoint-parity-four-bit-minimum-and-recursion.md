# The three-bit proper-host endpoint observer

Let X be a tournament with distinct ordered marks u,v. Work over F2. Write (G,H,S,T) for the two connecting-path counts (all and spanning) and the two ordered disjoint path-pair counts (all and spanning), with the first path starting at u and the second ending at v. Singletons are allowed. Both marks are inside X, and X replaces a single vertex of an outer tournament Q by uniform cross arcs. The output of an observer consists only of the two single-path parities in the completed tournament.

The [recursive four-bit formulas](https://github.com/eliottcassidy2000/each-problem/commit/dd255b4d09465212f3852d43735cefad28dbe198) give the required upper bound. In a **proper** outer host (at least one outside vertex), the exact continuation quotient is (G,S,T), of size eight: H is invisible to every proper host, and two proper hosts already distinguish all eight states. If the identity host is included, the exact quotient has sixteen states. These lower bounds hold with the input fiber's size fixed at five.

## Upper bound, directly by path projection

A connecting path confined to X contributes G to the unrestricted bit and cannot span a proper extension. Every other connecting path projects to an outer run word starting and ending at the marked outer vertex. Two spare runs in the same fiber can be swapped, a fixed-point-free involution on lifted paths with that run word. The initial and final runs are not spare. Thus the marked vertex occurs either twice or three times and each other vertex at most once. Two marked runs contribute S (unrestricted) or T (spanning); adding one spare run in X contributes S+T in either case. Indeed after fixing the two marked runs, each nonempty remaining subset has an odd number of Hamilton paths by Rédei's theorem, so the parity of all spare paths and of spanning spare paths both equal one when the remainder is nonempty and zero otherwise. Unmarked visited fibers have multiplier one, by the same theorem. No term uses H.

## Sharpness using only connecting-path outputs

The proper two-site host X→x gives the read (G,0). The proper directed triangle X→x→y→X with singleton x,y gives the read (G+S,T): a path leaving X and returning must traverse both outside singletons once, and cannot leave a second time. These two contexts recover G,S,T without querying a two-path pack. The identity host reads (G,H), recovering the fourth bit when it is allowed. The strict distinction is between preserving a recursive state and observing it using only proper extensions.

## Explicit five-vertex witnesses

Label vertices 0,…,4 with marks 0,1. List pairs (i,j) lexicographically for i<j. Bit k of the mask is 1 iff pair k is oriented i→j. State below is GHST.

| State | Mask | State | Mask |
|---|---:|---|---:|
|0000|3|1000|2|
|0001|0|1001|1|
|0010|68|1010|69|
|0011|64|1011|65|
|0100|77|1100|76|
|0101|73|1101|72|
|0110|11|1110|10|
|0111|8|1111|9|

For reproducibility: for every nonempty subset I compute a[I] as the parity of paths on exactly I starting at 0, b[I] as the parity ending at 1, and c[I] as the parity starting at 0 and ending at 1. Use endpoint-mask DP, with the singleton base cases, by appending along an arc (prepend for b). Then G=xor_I c[I], H=c[all], S=xor_{I∩J=∅} a[I]b[J], and T=xor_{I disjoint from J, I∪J=all} a[I]b[J]. Enumerating the 1024 masks gives the table. In particular mask 3 versus 77 differs only in H and is indistinguishable by every proper single-path host. This is a finite graph observer result, not a universality or Hamilton extremality claim.