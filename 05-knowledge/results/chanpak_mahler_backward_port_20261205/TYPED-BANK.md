# Removing the fixed-tail counting obstruction

The [physical response selector](README.md) by itself uses a single seven-vertex digit tournament G with \(q_2(G)=432\). That fixed board type cannot yield a selector for all absolute heights, even if its contact choices could be perfectly optimized.

## Capacity bound

For an ordered tail of blocks placed between a first vertex a and a last vertex b, with \(b\to a\), a Hamilton path using that backward arc chooses independently a split of each block into an ordered pair of possibly empty paths, to the left of b and to the right of a. Thus the core has at least \(\prod_j q_2(Q_j)\) paths (also multiply by the fixed positive prefix factor if desired). Adding the apex cannot lower this bound: insert it deterministically into any old path before the first vertex it beats, or at the end, and recover the old path by deletion.

For a fixed finite library of block types, type \(i\) has at most \(b_i=2^{|Q_i|}\) apex contact rows and cost \(c_i=q_2(Q_i)\). If \(\sum_i b_i/c_i<1\), then for some \(\sigma<1\) also \(\sum_i b_i/c_i^\sigma<1\). Summing over all finite ordered words with \(\prod c_i\le X\) bounds the number of possible starting heights by \(O(X^\sigma)\): majorize their indicator by \((X/\prod c_i)^\sigma\) and sum the geometric series. By the prime number theorem that fails to cover even all prime heights. A fixed finite bag of prefix variants does not alter the conclusion.

Here each seven-vertex type costs 432 and has at most 128 contact rows, so the mass per type is **\(128/432=8/27=(2/3)^3\)**. One type is too sparse; even three yield only \(8/9\). At least four same-cost types are needed to remove this particular obstruction. This is a necessary capacity condition, never a guarantee of distinct heights.

## Seven types, ready for backward selection

I found seven actual seven-vertex block types with the **same** pair \((q_2,q_3)=(432,4293)\), and distinct multisets of local response digits D (so they are nonisomorphic). The replay lists their outgoing masks. The common rational base remains \(159/16\) and the scale for a signed residual remains \(-72\cdot27^{k-1}\).

For each node type, keep only signed contact differences whose raw D sum is divisible by three and whose normalized digit d satisfies \(|d|\le723\). Such digits preserve the backward retreat budget in the preceding construction. At any target residue there are at least **three** eligible block types. An exact two-step check gives stronger freedom: at least **17 distinct ordered type pairs** can be used at every two-step residue, then the process can continue using the same bound. To see what must be checked, if \(z=R\,16^{-(k-1)}\bmod159^2\), the first digit obeys \(d\equiv z\bmod159\), and the next normalized residue is \(16(z-d)/159\bmod159\). The program checks all \(159^2=25{,}281\) values. Minimum 17 is attained, for example at 782. A final block of the original type still handles every terminal value.

Consequently **for each requested signed response**, an input of k blocks has at least \(17^{\lfloor(k-1)/2\rfloor}\) different typed template words on which it can be achieved, in addition to contact choices inside the blocks. This is a proper enlargement of the admissible family, not just relabeling one digit tournament. Its capacity is no longer ruled out by the fixed-type counting argument above: controlling two steps gives more flexibility than applying the singleton three-type lower bound independently. The same Hamiltonian height could still occur on many typed words. The next test is the image and connectivity of the actual starting values under the compatible type exchanges, not just how many types are legal.
