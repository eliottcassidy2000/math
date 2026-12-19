# The sum filtration reads a joint rank law; its left hull can restore all the mass

## Pinned original-to-edition edge

[Original M59505.w773254/v078602](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59505.lean#L63-L67) calls [M39137.w773254](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M39137.lean#L106-L123). The [reading edition's valid_sum](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/fe0ec88355439d49051f6498392733298da1cf28/Edition/P/Auxiliary/F/FiltrationConstructionRules.lean#L130-L144) uses the same operation. Put R(c)=join over a of X(a) meet Y(c−a); the operation is S(c)=inf over b<c of R(b), not R(c). The source verifies validity via a pointwise tail comparison and this left infimum. The calculation below gives an exact scalar law in the continuous finite-valuation setting; it is not a Lean build.

## Rank law

Let L be a complete lattice with a finite separated monotone valuation v, normalized by v(bottom)=0, modular in the sense v(A join B)+v(A meet B)=v(A)+v(B). Assume continuity of v for directed joins and filtered meets. Let X,Y be decreasing left-continuous filtrations with lattice limits top at −∞ and bottom at +∞. Write m=v(top). Then there is a finite Borel measure μ of mass m on R² uniquely given by
    μ([a,∞) × [b,∞)) = v(X(a) meet Y(b)).
For A≤a and B≤b the rectangle [A,a)×[B,b) has mass
    v(X(A)∧Y(B)) − v(X(a)∧Y(B)) − v(X(A)∧Y(b)) + v(X(a)∧Y(b)).
It is nonnegative: apply modularity to X(a)∧Y(B) and X(A)∧Y(b), whose join lies below X(A)∧Y(B). Left-continuity and the four marginal limits follow from the assumed lattice limits and continuity (meet with a fixed element commutes with infima; along a directed join, modularity bounds the mass lost under meeting by the mass difference in that chain). These are the usual distribution-function extension conditions, using reflection to obtain right-continuous lower-rectangle values.

For an exact finite witness take a₁<⋯<a_k and put Z_i=X(a_i)∧Y(c−a_i). For i≥2 the previous join lies under Y(c−a_{i−1}), while X(a_i)∧Y(c−a_{i−1}) is contained in Z_{i−1}. Hence
    Z_i ∧ (join_{j<i} Z_j) = X(a_i) ∧ Y(c−a_{i−1}).
Rank of the finite staircase is thus exactly μ of the union of the associated closed upper rectangles, by induction using modularity. All finite staircase unions are inside {u+v≥c}; rectangles with rational split a cover {u+v>c}. Taking their directed rank supremum gives
    μ{u+v>c} ≤ v(R(c)) ≤ μ{u+v≥c}.
For b increasing to c from below, both bounds tend to μ{u+v≥c}, using continuity from above. Therefore
    v(S(c)) = μ{u+v≥c}.
In particular the convolution's signed first moment is the sum of the two signed first moments when each is integrable. Its absolute first moment is at most the sum of the two absolute first moments, since the marginals of μ are the rank laws of X and Y. The coupling is fixed by joint ranks, not by the separate marginal ranks or their independent product.

## Sharp controls

In the Lebesgue measure algebra of [0,1], take X(a)=[u≥a] and Y(b)=[1−u≥b]. Their rank coupling is uniform on the antidiagonal. At c=1 every individual meet is zero (at most a singleton) and therefore R(1)=0 even though there are uncountably many split parameters. For c<1 the strict region has full mass, and hence S(1)=top. The full-mass repair is sharp even though each input has a continuous scalar rank profile. Whenever the sum law has no atom at c, the two rank inequalities squeeze to equality and separatedness forces S(c)=R(c).

For a finite-dimensional vector-space lattice the raw operation already works: only finitely many distinct flag steps occur. Equivalently, use all pairs of distinct step weights to form a finite staircase that attains the closed event including ties. Same marginals can still lead to completely different output: on a 2-dimensional space take weights 0 and 1 in both filtrations. Align the weight-one lines and the sum weights are {0,2}; make the two lines distinct and they are {1,1}. This is an exact failure of replacing the joint data with two separate rank histograms. It does not supply cross-prime comparison maps or an absolute-shtuka definition.
