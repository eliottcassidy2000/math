# A canonical signed-residue compressor for a sparse fold alphabet

Let \(E\) be a finite selectable driver alphabet with maximum \(C>0\) and gcd \(g\). For every finite horizon \(B\), one word in the folds \(h\mapsto |h-e|\), \(e\in E\), acts simultaneously on **every** integer \(0\le h\le B\) as
\[
\rho_g(h)=\min(r,2g-r),\qquad r=h\bmod2g,\quad 0\le r<2g.
\]
Another word produces \(g-\rho_g\) throughout. The constructive length bound is \(O(1+B/C+C^2/g)\).

The [signed-residue necessity](https://github.com/eliottcassidy2000/math/commit/a5ea12a100a48bd7718edffddfb062a402403826) and the parallel [shared class-merging theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/508305e3ae86343538af39e104d4b35d1ae2df9e/abstract-concepts/gilbreath-selectable-fold-exact-signed-residue-quotient.md) identify which addresses coalesce. Here the word also sends every class to its actual canonical representative, with a specified common orientation. A separate formula below gives the exact smallest achievable distance even between classes that cannot merge.

## Simultaneous compression

Start with the entire real interval \([0,\max(B,C)]\); integer endpoints are preserved. Repeated \(C\) folds get the interval inside \([0,C]\), an invariant range. Among reachable intervals choose one of minimum integer width. No future fold can place its driver strictly inside either this interval or any onward image: that would strictly decrease width, since both distances from the driver to the endpoints are strictly below the old width. Hence all onward folds act affinely on the interval, with slope equal to one of the two signs. In particular they act on its center by the usual scalar absolute-value fold.

Use the doubled center \(u\) with doubled drivers, so \(u\) is integral even when the center is half-integral. For \(0\le u<2C\) a subtraction of \(2e\bmod 2C\) is implemented by folding at \(2e\) then, if the subtraction was negative, also at \(2C\). Such subtractions generate the subgroup of multiples of \(2g\), so at most \(C/g-1\) modular subtractions suffice to reach the representative \(r=u\bmod2g\). If \(r>g\), first reflect in the driver \(2C\) and instead steer to \(2g-r<g\). If \(u=2C\), one fold at \(2C\) suffices directly. The center can therefore be placed in \([0,g/2]\) in the original coordinates, without changing the minimum width. Its left endpoint is nonnegative, so its right endpoint is at most \(g\).

For an explicit algorithm, propose this short steering word from the current center. Apply it until the first strictly interior driver; such a fold decreases integer width, so restart after it. If none occurs, the whole steering word tracks the center and finishes inside \([0,g]\). There are at most \(C\) restarts and each episode takes at most \(2C/g+1\) folds. The initial \(C\) folds and this procedure give the stated bound.

At every fold \(\rho_g(|h-e|)\) is \(\rho_g(h)\) if \(e/g\) is even, and \(g-\rho_g(h)\) otherwise. This follows by reducing \(e\) modulo \(2g\) and using sign invariance of \(\rho_g\). When all outputs lie in \([0,g]\), the transformation must thus be exactly one of the two claimed maps. To obtain the other orientation, prepend a driver with odd \(e/g\), which exists by the gcd definition; it preserves \([0,\max(B,C)]\), so the same compressor still works.

## Exact smallest separation of a pair

For same-parity \(x\le y\), put \(c=(x+y)/2,\ t=(y-x)/2\), and write \(\delta_g(v)\) for the distance from \(v\) to the nearest multiple of \(g\). The minimum attainable separation of this pair is
\[
2\min\{\delta_g(c),\delta_g(t)\}.
\]
The unordered pair of numbers \(\{\delta_g(c),\delta_g(t)\}\) is invariant: a fold outside the pair replaces the center by \(|c-e|\) and keeps the radius, and an interior fold gives center \(t\) and radius \(|c-e|\). This gives the lower bound, since radius is at least its distance to \(g\mathbb Z\). For equality, apply the canonical word to both heights. The folded difference \(|\rho_g(x)-\rho_g(y)|\) satisfies the formula: reduce each input mod \(2g\) and reflect it independently into \([0,g]\). Such a reflection swaps center and radius up to sign mod \(g\), and shifts by \(2g\) do not change their distances. For the two folded representatives, center lies between radius and \(g-\text{radius}\), so radius is the smaller of the two distances and is already at most \(g/2\).

This extends the [adjacent midpoint test](https://github.com/eliottcassidy2000/math/commit/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03). The [periodic core](https://github.com/eliottcassidy2000/math/commit/5e2f555f013247526084496c25fa25592580e2c9) has a related interval compression, but there the block cannot be chosen. The [signed Collatz CRT clock](https://github.com/eliottcassidy2000/math/blob/8c4b1523ce6c72769e1808eaa464c22c04c3dc83/05-knowledge/results/chanpak_collatz_norm_clock_20261115/dyadic_clock.py) motivates keeping a common sign when reducing an address; the [marked-read distinction](https://github.com/eliottcassidy2000/math/commit/298274c12de1a7eaad861de79288d44c5e2bd400) motivates demanding one calibrated word rather than pairwise certificates. No claim is made about driver supply in prime arrays.
