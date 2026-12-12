# Three lower-coordinate charts suffice for full smooth cubic menus

This sharpens the fixed-box construction in the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797048405295699). Use the fixed integer map
$$
\Phi(x,y,z)=(x+y+z,\ x^2+y^2+z^2,\ x^3+2y^3+4z^3).
$$
There exist **three fixed integer lower-shift vectors**, independent of the prime, such that for every sufficiently large $p$ a menu using only those vectors and at most
$$
\frac{3}{\log(144/53)}\log p+O(1)
$$
total shifts covers the full cube by nonsingular witnesses. One choice of a shift and witness modulo $p$ then provides a unique compatible lift of that witness through every $p^a$. This is not a common shift selection across different primes, or an integer height claim.

## Choosing the three lower vectors

Take a fixed nonzero polynomial $F(s,t)$ over $\mathbb Q$ whose zero set $Z$ contains all bad lower slices for the $(1,2,4)$ branch certificate. Enlarge it if needed to contain the singular conic parabola $3t=s^2$. Off $Z$, the sliced cover has group $S_6$ and only boundedly many finite exceptional values. The missed proportion when we insist on unramified witnesses is $q+O(p^{-1/2})$ uniformly, with $q=53/144$. The first two coordinate gradients are independent there, so a regular point of the sliced third coordinate is a nonsingular point of the full map.

Choose $h_0=0$ and $h_1\in\mathbb Z^2$ so $Z$ and $Z+h_1$ have no common irreducible component over $\mathbb C$. Such a shift exists: for each pair of irreducible components the coincidence shifts are empty or a coset of the stabilizer of one. An irreducible curve invariant by a nonzero translation must be a line parallel to that translation, by taking the Zariski closure of each translated orbit. Thus each excluded set is contained in a proper affine line or a point. Now choose $h_2\in\mathbb Z^2$ avoiding all component coincidences with the first two curves and avoiding all shifts that translate $Z$ through any point of $Z\cap(Z+h_1)$. The latter intersection is finite by Bézout, and each new restriction is a proper translated curve. The integer lattice is Zariski dense. This gives pairwise finite intersections and no triple intersection. These properties persist over the algebraic closures of all sufficiently large prime fields, by elimination for the pairwise intersections and an affine Nullstellensatz certificate for the absence of triple intersections.

## The exact balance in the count

A lower target encountered by $b$ of the three bad curves, $b=0,1,2$, lies in a stratum of size at most $O(p^{2-b})$. Including its vertical target makes at most $O(p^{3-b})$ points. Give each chart $r=\lceil \log p/\log(1/q)+C\rceil$ independently uniform vertical offsets, for a sufficiently large fixed $C$. The point has $3-b$ good charts, so its total miss probability is at most $(q+O(p^{-1/2}))^{(3-b)r}$. The expected residual over every stratum is $O(q^{(3-b)C})$. Their sum is less than one by the choice of $C$. This integer-valued residual is therefore zero for at least one menu. An averaging search can make the same selection deterministically, and removing duplicate shifts causes no loss.

The coefficient is exactly the same as for the larger box. The reason is that each lost chart is paid for by a full power of codimension in the count. Hensel lifts each selected unramified witness while keeping the chart and its integer shifts fixed.

## Why two charts do not suffice for this particular certificate

This is a limitation of the uniform-random first-moment proof that discards bad slices, not a lower bound on designed covers. With two distinct lower shifts, consider the shifted singular parabola corresponding to the more heavily sampled chart. If the other bad curve contains it, such targets have no usable chart under this rule. Otherwise it has only $O(1)$ intersections with the other bad curve, so $\gg p^2$ targets there have just the less sampled chart available. For $m$ total independent uniform vertical offsets, that chart has at most $m/2$ draws. Its miss probability on those good slices is at least $(q-O(p^{-1/2}))^{m/2}$. Hence the expected residual there cannot be below one at $m=3\log p/\log(1/q)+O(1)$. Three lower shifts are minimal for retaining that coefficient with this method.
