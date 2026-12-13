# Which chronology inversions change a Gilbreath height?

For nonnegative heights and drivers, set F_c(x)=|x-c|. If a≤b, then

    F_b(F_a(x)) − F_a(F_b(x)) = 2 min{x,a,b−a,(b−x)_+}.

For x≥b both compositions agree. If x<a their difference is (b−a+x)−|b−a−x|=2min(x,b−a). On a≤x<b the difference is (a+b−x)−|b−a−x|=2min(a,b−x). These expressions give the displayed formula, including ties.

In particular swapping a unit driver past a hot driver b≥2 has an immediate cost of exactly two iff 1≤x≤b−1. Outside that entrance interval the swap is invisible to *every* common suffix. Inside it the common suffix can erase or reverse the signed difference, but it cannot magnify it, because every fold is 1-Lipschitz. For a sequence of adjacent swaps, the terminal height change is at most twice the number of dangerous swaps, using the actual entrance in each intermediate word. All terminal changes are even. Thus there is no need to charge every chronology inversion. For example, with initial 1 and a=1,b=4 the outputs before the suffix are 4 and 2; suffix driver 4 reverses them to 0 and 2.

In the [chronology-loss witness](https://github.com/eliottcassidy2000/abstract-structures/commit/c6210e646aba2e72982a585c38b1ba7bca20f637), move the initial unit across the 4 at height 1. This is one dangerous swap. The common last two units keep the full difference: the real order ends at 2 and the reordered one at 0. This repair is an explanatory comparison, not a legal permutation of prime drivers. Any use in a proof would need arithmetic control of the dangerous entrance windows on actual prime diagonals.