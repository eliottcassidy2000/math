# Exactly when two-batch tree repair attains the degree lower bound

Following the [half-order bound and order-nine census](https://github.com/eliottcassidy2000/math/blob/d209dea6165250a03130a1884ee653c6d85f9093/research/bott-two-batch-degree-half-order-sharp-and-order-nine.md), let B(T) denote the spent-lie cost of finding an endpoint in a full one-tree candidate set with two batches of edge cuts. There is a sharp branch test at every order.

At any maximum-degree vertex v of a tree, write D=deg(v), b for the number of branches of size at least two in T−v, and L for the largest branch size (use L=1 when all are leaves). Then

    B(T)=D  iff  L ≤ D−b+1.

To reach the degree lower bound, the transcript at v must use exactly its D incident edges: only those distinguish v from each of its D neighbors. Thus the entire first batch consists of edges incident to v. If k of these are cut, its remaining component has 1 plus the sum of the sizes of the D−k retained branches. The last batch must read all edges of that component, so each retained branch must be a singleton. Consequently k≥b. If b>0 then the largest nontrivial branch is already detached; its final cost L−1 implies L≤D−k+1≤D−b+1. The converse cuts exactly the b nontrivial branches first and reads out the indicated component. This criterion holds at *every* maximum-degree vertex if it holds at any. It includes the previously established half-order sufficient bound, but can succeed far below it.

## First odd order: all exceptions, not just a double star

At n=2D+1, the branch-size excess Σ(s_i−1) is D. Hence L+b−1≤D+1, with equality precisely when all other nontrivial branches have size two. The trees missing the degree bound are therefore exactly those where at a maximum-degree vertex the nontrivial sizes are

    (D−b+2, 2, ..., 2),     1≤b≤D;

the remaining D−b branches have size one. All these trees cost D+1: the same first b cuts give the upper bound. The completely subdivided D-star is the b=D exception, with just one maximum-degree vertex for D≥3. This gives a structurally different obstruction from the adjacent centers example.

## Labeled enumeration at n=2D+1, D≥3

Let R_D count the bad trees with a specified maximum-degree vertex. For b<D put ℓ=D−b+2. The long branch is distinguished, has ℓ labels and ℓ^(ℓ−1) rooted Cayley trees; each size-two branch has two roots, canceling the factorial 2! in the atom allocation. The size-one and size-two branches are unordered within each size. At b=1 only, exclude ℓ possibilities in which the long branch is a star rooted at its center (the extra edge back to v would make that center degree D+1). If b=D all branches are size two instead. Thus

    R_D = (2D)!/D!
          + Σ_(b=1)^(D−1) (2D)! [ℓ^(ℓ−1)−ℓ·[b=1]]
                                    / (ℓ! (b−1)! (D−b)!).

There are at most two degree-D vertices, since three multiplicities D−1 would exceed the Prüfer word length 2D−1. Any tree with two such vertices is bad: if they are nonadjacent the first batch has no common incident edge, and if adjacent their one shared edge cannot leave both components of size at most D. Therefore subtract precisely one duplicate per such tree. Its Prüfer word uses two labels D−1 times and one distinct label once. The number of bad labeled trees is exactly

    (2D+1)R_D − binom(2D+1,2)(2D−1)(2D−1)! / ((D−1)!)².

This gives 11,550 for D=3, 1,048,320 for D=4, and 89,209,890 for D=5. At nine vertices the figure is specifically for degree-four trees that need five reads, not the full five-read census.

### The sharp cutoff is a worst-case phenomenon, exponentially rare at high D

For a specified degree-D vertex the unconstrained Prüfer count is U_D=binom(2D−1,D−1)(2D)^D. Put θ=e/(1+e). In the R_D sum set j=b−1 and use ℓ=D+1−j. By Stirling, ℓ^(ℓ−1)/ℓ!∼e^ℓ/(√(2π) ℓ^(3/2)). Weight the binomial sum by e^(−j): the tilted j is Bin(D−1,1/(1+e)), so ℓ/(θD)→1 and exponentially small tails do not affect the asymptotic. The all-pairs endpoint and the excluded star contribution are negligible. It follows that

    R_D ∼ [(2D)!/(D−1)!] · e²(1+e)^(D−1)
                                / [√(2π) (θD)^(3/2)].

Dividing by U_D and applying Stirling again gives asymptotic bad fraction

    2√(e(1+e)) · ((1+e)/(2e))^D.

This also holds for uniformly labeled trees of **maximum** degree D. Double-center corrections are negligible compared with (2D+1)R_D, and a specified degree-D vertex can coexist with a degree-(D+1) vertex only if the latter uses every other remaining Prüfer symbol. Those excluded trees are negligible even at the displayed exponential scale. Thus at the first odd order where a one-read surcharge is possible, almost every tree of maximum degree D still pays exactly D.

This concerns the spent-lie full-product tree model; it is not a statement about arithmetic offsets or the integer Gilbreath wall.
