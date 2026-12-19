# The exact missing Smith factor on a minimal Boolean moment face

This sharpens [the all-prime Boolean moment lift](gauss-coordinate-hypergraph-boolean-moment-lift.md) on affine faces at its first possible failure size. It is a local marked-lattice result, not a global shtuka construction.

Let X be the 2^m points of an m-dimensional affine plane in F_2^r (m≥2), represented as binary vectors over Z. Let M have these points as columns and all squarefree coordinate monomials of degree at most m−1 as rows, including the constant.

**The Smith profile is (1,…,1,0) or (1,…,1,2), with 2^m−1 leading units.** The zero case occurs exactly when, after selecting independent coordinate pivots, every other coordinate is constant, a copy of a pivot or the complement of a pivot. In the other case a *single* extra test already supplies the 2 above the pivot rows. Thus nontrivial XOR changes an integral rank failure into one binary defect: no odd prime or mod-4 Smith factor survives.

Proof. Write pivot values as z∈{0,1}^m. Their squarefree monomials, including the top product, form a square zeta matrix of the Boolean lattice, with determinant one (order by inclusion). In this unimodular row basis the pivot rows give the first 2^m−1 standard generators. The only remaining coordinate of any row f is its top finite difference Df=Σ_z (−1)^(m−|z|) f(z). Hence the last Smith entry is the gcd of these differences.

Modulo two every row is a product of at most m−1 affine linear forms in z, of Boolean degree at most m−1. Its full difference therefore vanishes mod 2. If all coordinates are constants or single-pivot copies/complements, all integer differences also vanish since each product uses at most m−1 pivots. Otherwise take an extra coordinate f that is XOR of two or more pivots, possibly plus 1. Choose two pivots that occur in f and multiply f by the product of *all other* m−2 pivots. This is a permitted row. Only the two chosen pivots still vary on its support, and their XOR or XNOR has second difference ±2. That gives the gcd exactly 2. For m=3 the new row is quadratic: on (a,b,c,a⊕b) the read c(a⊕b) gives −2.

Repair: a literal marking with one extra row fixes the defect; use the pivot top product (difference 1). Over odd primes no extra row is necessary on a nontrivial XOR face. The same alternating difference that detects the XOR carry measures the precise loss caused by forgetting the marked pivot routes; a total count of an eight-face cannot make this distinction.
