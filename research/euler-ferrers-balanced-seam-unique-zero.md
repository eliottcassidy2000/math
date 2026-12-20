# The balanced Ferrers seam has a unique nearby true zero

[Hadamard's strict residual](https://github.com/eliottcassidy2000/math/blob/a2c86a359710327cd73281da5e88954522b09a27/research/hadamard-ferrers-balanced-jump-strict-residual.md) proves a true zero exists at distance Θ(h^β) to the right of the moving-slope balance whenever 2q_->q_+>0. It is unique throughout the fixed neighborhood used in that proof, for all sufficiently deep refinements.

Write g(x)=Q(3hx)/8, a=a(b), and c(b)=q_+/a(b)−b. The strict left margin in Hadamard's calculation allows the left correction to be integrated without clipping. The entire correction to the frozen profile is exactly

    −4∫_0^b g(x) dx + 4∫_0^M ([a(c−x)+g(x)]_+ − [a(c−x)]_+) dx,

using x as distance from the seam on each side. Any fixed sufficiently large M works for all b in this neighborhood at large n: the right correction beyond c is confined to width O(h^β), and the ternary local formula holds throughout the fixed window. This also follows by combining the right J term with the positive strip in the linked proof.

For a fixed x and fixed g≥0, the function [z+g]_+−[z]_+ is nondecreasing in z. Thus the integrand is nondecreasing in c. It is nonincreasing in a: for x≤c it equals g independent of a, whereas for x>c the baseline vanishes and increasing a only lowers the remaining positive part. As b increases, a(b) increases and c(b) strictly decreases. Consequently the entire right correction is nonincreasing. The left correction is strictly decreasing, since g(x)>0 for x>0. This proves uniqueness without needing continuity of the Cantor quantile or separating its dense jumps.

More quantitatively, for two points b_1<b_2 in that neighborhood the decrease in the total correction is at least 4∫_(b_1)^(b_2)g(x)dx, comparable from below to h^β(b_2−b_1) because b stays bounded away from zero. This gives an inverse error bound for identifying the true crossing from a certified cost interval. This is confined to the synthetic strict-margin seam.
