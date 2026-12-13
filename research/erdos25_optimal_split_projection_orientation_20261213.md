# Erdős #25: optimal directional projection pricing beyond a spectral bound

Use the same repeated prime-deletion blocks and activation model as the [missing-prime lift](https://github.com/eliottcassidy2000/math/blob/24077adfd237b2f5d0f90ee2d8ffdf3d495821ee/research/erdos25_prime_deletion_blocks_lifted_faces_20261213.md). The [reciprocal spectral atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2100f1e3105fd4fb5b31a3796d2568670cc243bd/abstract-concepts/erdos25-reciprocal-projection-spectral-budget.md) supplies the two-direction minimum for each overlap; here we preserve that minimum rather than replace it by the geometric mean. The result is on a subclass of [Erdős #25](https://www.erdosproblems.com/25).

For types a,b in a body let r_{b,a} be the fraction of residues used by type b at the prime omitted by a. One of the two valid directional bounds charges r_{b,a} to type a; the other charges r_{a,b} to type b. Define the optimum uniform fractional price

    Γ = min_{θ} max_a Σ_{b≠a} θ_ab r_{b,a},
    θ_ab+θ_ba=1, θ_ab≥0.

The exact worst-case price obtainable from the two-direction minimum is Γ:

    Γ = max_{x≥0, Σ_a x_a=1} Σ_{a<b} min(x_a r_{b,a}, x_b r_{a,b}).

To see this, write the min term as the minimum of θ_ab x_a r_{b,a}+θ_ba x_b r_{a,b} over the edge's segment. The sum minimizes separately per edge. Interchange min and max by finite linear-programming duality (equivalently finite minimax, since the segments and simplex are convex hulls of finite sets). Maximizing the resulting sum over the simplex picks the maximum loaded type. Thus this is the best **uniform price for the marked overlap bound**; it is not a necessary condition for density.

## Density consequence

Condition using the moduli that absorb all body primes of touched groups, exactly as before. Let A_a be a type's actual witness load in an untouched body, α the total conditional load, and β the conditional Haar mass of the entire tail union. The unordered a,b interaction is at most K_X min(A_a r_{b,a},A_b r_{a,b}). Normalize the A_a within each body and sum: if Γ≤G uniformly, the two ordered cross-type terms have combined charge at most 2G K_X α. Untouched same-type faces and the diagonal cost another 2K_X α; coprime terms are bounded by α². Cauchy and α≤K_X give α≤(3+2G)K_X β, so averaging and the same distinct-tag count establish natural and logarithmic density. No projection in a touched body needs to be charged.

The triangular orientation is one feasible choice of θ. The spectral condition also implies Γ≤λ_max(W)/2, because with x_a=v_a² each min is ≤v_a v_b W_ab for W_ab=sqrt(r_{a,b}r_{b,a}). Hence optimizing directions never makes either sufficient condition worse.

## An integral payment scheme costs at most one extra

There is also a deterministic unshared assignment of every overlap to one of its two types with maximum load at most Γ+1. For each type, sort its fractionally assigned edges by descending endpoint price r_{b,a}≤1. Place these fractional job masses in consecutive bins of capacity one, splitting at bin boundaries. The fractional incidences between edges-as-jobs and bins are a fractional matching that gives every job mass one. Hall's condition follows by summing the available fractional mass in any job subset, so match every job to a single eligible bin. A job matched to bin j≥2 costs no more than the *entire fractional price of the preceding full bin*, by the sorting. The first bin costs at most one. Summing gives the claim. Thus uniform boundedness of the exact minimum-based price is equivalent to existence of a bounded-cost integral orientation, even though the number of charged labels can be unbounded.

## Separation from both fixed triangular and spectral bounds

For each n choose 2n body primes all larger than 2n, with the n primes of A smaller than the n of B. Bodies can be chosen pairwise disjoint and all tags free. Let each A-type use every residue at each B-prime. Let each B-type use floor(p_a/n) residues at each A-prime p_a. Within each side, prescribe exactly one residue per coordinate. Take all marked sets to contain zero; the finite Cartesian products are realizable by CRT, and allocating disjoint tag pools to their records realizes exactly the stated projections. In particular a selection of all-zero records witnesses genuine compatible pairs.

Charging every cross edge to its A-end costs at most n·(1/n)=1 per A-type. Assign same-side overlaps arbitrarily; their cost per type is <1/2. So Γ≤3/2. In contrast the old 'larger omitted prime pays' budget charges n to each B-type. The reciprocal matrix has all n² cross entries at least 1/sqrt(2n); the all-ones unit vector gives Rayleigh quotient ≥sqrt(n/2), which diverges. This supplies a strict separation from **both** earlier sufficient conditions, by genuine residue projections rather than abstract edge weights. It does not cover bodies whose directional minimum itself has unbounded price.

The archive analogy is the [marked port budget](https://github.com/eliottcassidy2000/abstract-structures/blob/c24c814e9a655394acca057af17fd2c543f6e23f/concepts/guarded-computation/gilbreath-uncapped-joint-pascal-debt.md): the cost has to stay attached to the endpoint that carries its information. Symmetrization is useful when the two coordinates are balanced, but can erase the cheaper allocation in the asymmetric case.
