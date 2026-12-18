# Project Zeros: the first obstruction that passes every triple and the Gram test

The [three-line obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baa95328a4c641565856ae8bcff8c132e9195df8/sources/heraclitus-project-zeros-pairwise-filtration-law-gluing-obstruction.md) concerns a proposed extra simultaneous gluing of canonical pair laws, not an invalid inference in Lean. It fails already on a triple. There is also an actual five-flag system whose **every four-flag subsystem glues**, and whose correlation matrix is positive semidefinite, yet the full system does not glue. Five is the first possible size for fair two-step filtrations if every triple is checked.

## A rational filtration example, not just a probability table

Take V=Q³⊕Q⁵⊕Q⁵⊕Q³ (dimension 16). For i=0,…,4 let U_i be the sum of the first Q³ and the graph {(x,ix): x∈Q⁵} in the middle two copies. Give each flag the two levels −1,+1 as in the source ledger. The upper ranks are 8 and every distinct pair intersects in the first Q³, of rank 3. Thus the normalized joint laws from the [original threshold-intersection definition](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M81603.lean#L21-L23) have diagonal masses 3/16 each and opposite-sign masses 5/16 each. In particular the prescribed fair signs have correlation −1/4 off the diagonal.

The correlation matrix is exactly the Gram matrix of the normalized vectors e_i−(1/5)1: eigenvalue zero on the all-ones direction and 5/4 on its complement. Every set of four flags has a joint law: with probability 3/4 choose a uniform balanced sign split (two plus and two minus), and with probability 1/4 take independent fair signs. A balanced split has correlation −1/3, giving −1/4 after mixing.

But a five-sign sum is always odd. The proposed five-way law would have
     
    E[(S₁+⋯+S₅)²]=5+2·10·(−1/4)=0,
     
which is impossible. This is an exact integral obstruction behind an otherwise valid real Gram configuration.

## Why four flags are always enough if their triples work

Symmetrize by global sign so joint laws remain fair. Fix the first sign as a reference and write X,Y,Z for the other three signs relative to it. All three single moments a,b,c and three pair moments d,e,f are specified by the original data. The sole unknown Fourier coefficient is t=E[XYZ]. The eight cell masses must be

    (1+ax+by+cz+dxy+exz+fyz+txyz)/8.

A feasible t exists precisely when each lower bound from one parity is below each upper bound from the opposite parity. Such pairs of rows differ in one coordinate or in three. If one coordinate changes, adding their constant parts leaves the three-term marginal inequality for the reference and the two unchanged signs. If all three change, the sum leaves the marginal inequality for the triple not using the reference. Hence every required inequality is exactly one tested by a three-flag joint law. Finally restore a fair reference sign independently. This gives the sharp four-to-five cutoff without assuming a Gram test.

## Two exact repair costs

Each deterministic five-sign assignment disagrees on at most six of the ten edges, so the best average disagreement is at most 3/5 instead of the prescribed 5/8. Symmetric uniform weight on the 20 balanced sign patterns (two or three plus) attains 3/5 on every edge. Since fair pair-law TV equals the absolute change in disagreement probability, the sharp uniform repair is 5/8−3/5=1/40.

If the repaired law must split into 16 equally weighted integer rows while preserving fair margins, each pair disagreement count is even. Its target is 10; at least one pair must be at most 8 since the mean count is at most 9.6. Thus the sharp error is at least 2/16=1/8. Five different nonzero linear characters on F₂⁴ give five fair sign columns with pair disagreement count 8, attaining it. The continuous optimum first becomes attainable after fivefold common refinement: for 16m rows it requires the exact count (3/5)16m in each pair, so 5 divides m, and for m=5 four copies of each of the 20 balanced patterns work.

This is a K₅ obstruction after every triangular and tetrahedral restriction, even on an ordinary rational space. It prices an optional joint law that is not supplied by pairwise comparison; it neither alters the original Lean definitions nor constructs arithmetic descent.
