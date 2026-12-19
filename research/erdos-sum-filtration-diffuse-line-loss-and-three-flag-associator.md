# The raw sum loses exactly diffuse boundary mass, and three flags need not associate

[Heraclitus’s source trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a49559f2531f2e6a8e89ebb06c6efa9a1d504ca/research/heraclitus-sum-filtration-joint-rank-and-sharp-left-hull.md) relates the binary sum filtration to the measure determined by its joint ranks. Under the same continuous finite modular-valuation assumptions, there is an exact formula for the missing mass at each threshold. There is also a separate finite obstruction: binary sum is not associative on arbitrary flags of one vector space, even when there is no loss at any left hull.

## Exact mass removed by the raw split join

Let μ be the joint measure of the weights, R(c)=join_a(X(a) meet Y(c−a)) the raw split join, and S(c) its left hull. Then
```
v(S(c))−v(R(c))
 = μ{(u,v):u+v=c} − SUM_a μ{(a,c−a)}.
```
The sum is over the countably many points with positive mass. The omitted part is precisely the nonatomic mass of μ restricted to the line, not its entire atom in the *sum* distribution.

For a finite collection of splits the staircase identity equates the join's rank with the union of the corresponding upper rectangles. Its intersection with u+v=c consists of just the finitely many selected boundary points. Thus every finite join has rank at most the mass strictly above the line plus all point atoms on the line. Conversely rational splits cover the open region strictly above the line; add the split coordinate of each boundary point atom. This countable union realizes the upper bound in the finite-join limit, and continuity identifies it with v(R(c)). The left-hull rank already counts the entire closed event. In particular finite flags may have a sum atom yet need no repair.

Given only the two marginal measures α,β of equal finite mass, the largest possible repair at c over all couplings is exactly
```
mass(α_diffuse ∧ reflection_c(β_diffuse)).
```
Here reflection_c(t)=c−t and the meet of two measures takes the pointwise minimum of their densities with respect to their sum. Indeed the projected diffuse diagonal submeasure is bounded by both diffuse marginals. Conversely put their common submeasure on the line via u↦(u,c−u), and couple the two remainders arbitrarily (for example by a normalized product). This attains the bound; remaining marginal atoms cannot contribute to the diffuse line. For continuous probability marginals it is 1 minus their total variation distance after reflection.

## A finite three-flag obstruction

Take three distinct lines L,M,N in a two-dimensional vector space. Put weights (0,a), (0,b), (0,c) on the three flags with these respective high lines, where a,b,c are positive. Any two of the high lines split their flags in a common basis; their binary sum simply adds weights in that basis. Therefore (X+Y)+Z has weights
```
{ max(a,b), min(a,b)+c },
```
while X+(Y+Z) has weights
```
{ max(b,c), min(b,c)+a }.
```
This also holds when two relevant weights tie, since the intermediate flag is then constant on the two coordinates. At (a,b,c)=(3,1,2), the two outputs are {3,3} and {2,4}. No left hull repairs this: all step weights are finite and discrete. The signed first moment stays six, while the profile changes.

The same three distinct lines also show why the pairwise rank coupling cannot be assumed to extend jointly. Normalize total rank to one. In the indicator model of each high line, each high event would have probability 1/2 but every pair intersection would have probability zero. Three such events cannot coexist. The [marked pentagon](nemenyi-isothermal-braid-pentagon-marked-tournament-tensor.md) should therefore not be transferred by declaring arbitrary sum filtrations associative. With a common splitting (a common basis for the three flags), addition is pointwise and does associate. These are scalar lattice statements, not claims about a Lean build or cross-prime descent.
