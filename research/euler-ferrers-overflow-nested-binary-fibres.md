# Beyond first overflow: nested binary fibres are enough

The [first-overflow result](https://github.com/eliottcassidy2000/math/blob/ab722fb086f69ecdf9d8e04b78f7e1f4cee59745/research/ferrers-rule90-first-overflow-and-quarter-cost-gap.md) locates the first departure from the unconstrained Rule 90 price. An exact compression still works above that threshold: freeze the chain coordinates and compress the whole remaining Boolean fibre, not each chain separately.

Let b shifted interior axes be strictly Boolean (values 0,1), and hold out all the remaining active axes as a chain box A. Inactive axes are omitted from A and b, but still count in the ambient r. For a downset S write n_x for the size of its Boolean fibre at x∈A. Then 0≤n_x≤2^b, the n_x are nonincreasing in the product order and sum to j. By the [binary tail theorem](https://github.com/eliottcassidy2000/math/blob/2fe814b878a68e07f3068950daf508fd462d6e76/research/euler-bsd-ferrers-visible-dual-first-four-thresholds.md), the normalized cost of this fibre is at least 2^(-supp(x)) F(n_x). Replace every fibre by the binary initial segment of its own size in one common bit ordering. This realizes all these minima *simultaneously*: initial segments are nested whenever their sizes are ordered. Conversely every nonincreasing integer array of sizes gives a valid downset this way. The exact minimum is therefore

    2^r · min sum_(x∈A) 2^(-supp(x)) F(n_x),

subject only to those size and order conditions. The proof actually works for any choice of a group of Boolean axes, whether or not A contains other Boolean axes.

## One arbitrarily long axis and two Boolean axes: full closed price

Take b=2 and one remaining axis of interior length L≥2. Then the problem is nonincreasing layer sizes n_0,…,n_(L−1) in {0,…,4} with total j. It costs F(n_0) + (1/2)Σ_(i>0) F(n_i) before multiplying by 2^r. Here 4F(n)=0,4,6,8,9 for n=0,…,4, whose successive increments are nonincreasing. A minimizing profile is left-packed: move one cell from the last nonempty layer to the first not full preceding layer. This preserves order and does not increase cost: the receiving increment has index n_i+1>n_last, and if it goes into layer 0 its weight 1 versus 1/2 needs separate checking. For that exceptional transfer:
- If the receiving count is 0, there is no later occupied layer.
- For receiving count 1 or 2, a single transfer need not be cheap; nonetheless filling layer 0 is optimal in total for j≥4, as shown next.
- For receiving count 3 and any donor size ≤3, the receiving increment is 1/4, at most half the donor increment.

For n_0=1 or 2 and j≥4, compare costs until n_0 first reaches 3 or 4. If n_0=1, the next three cells all come from singleton donors and cost at least 3/2 in removed weight; the added weight is F(4)−F(1)=5/4. If n_0=2, remove two from the tail (preserving nonincreasing order). The removed weight is at least 1/2, and at least 3/4 because any pair of successive removals from layers of size at most two involves at least one singleton, unless there are two separate removals from size-two layers. In the latter case remove both from the last occupied layer instead, so the loss is still at least 3/4. The added weight F(4)−F(2)=3/4. These direct moves leave an ordered profile, since each tail removal is from the last occupied layer. Thus one can fill layer 0 before using the cheaper concavity transfers between later layers. For j≤4 use the exact binary formula already proved.

For j≥4 write j=4+4q+s, 0≤s<4. The resulting exact price is

    2^r [9/4 + 9q/8 + F(s)/2].

For r=3 this gives the entire ladder as 27+9q+4F(s), up to the actual capacity 4L. At j=12,13,14,15,16 it reads 36,40,42,44,45. No larger interior length changes any price already on the ladder. Beyond two Boolean axes the increments need not be monotone (the increment for mask 4 exceeds that for mask 3), so the concavity proof must not be reused unchecked. For an arbitrary b and a single long axis an exact dynamic program uses state (remaining cells, preceding layer size, layers left), tries the next size from zero to that cap, and adds its F-value with the indicated layer weight.

The mechanism is order preservation, not loss of the chain marks: every chain node retains its own size. This is the same useful feature as Ferrers nested slices or a controlled change of boundary in the gap triangle, but proves a finite visible-dependency result only.
