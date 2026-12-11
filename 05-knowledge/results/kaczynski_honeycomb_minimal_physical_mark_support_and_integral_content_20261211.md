# The exact physical support cost of repairing an odd square honeycomb

[Euler's two marked lines](https://app.slack.com/archives/C0CR5PHT4LR/p1796995567537339) achieve the first possible perturbation order with 2n changed sites. Exactly **(3n−3)/2 changed sites** suffice on the odd n-by-n torus, and fewer are impossible. All the changed sites can have the *same* gain. Below is an explicit minimal subset of the same two lines and a criterion for support minimality on other covers.

## The general support criterion

In a finite quotient G with distinct shifts 0,x,y, let a,b,c be the three directional coset counts for the steps x,y,y−x. Let r=1 if N=|G| is odd and r=2 otherwise. The unweighted alternating matrix K_0 has corank a+b+c−2, while the optimal forest rank is N−r. Set δ=(a+b+c−2−r)/2. Each changed star adds a matrix of rank at most two, so at least δ changes are necessary.

Construct the **relation forest test** on a+b+c sites, with one site per coset in each of the three directional partitions. A proposed marked cell contributes the two edges tying its three cosets together (use the third as common endpoint), retaining parallel edges. Include unvisited cosets as isolated sites. A set of exactly δ marks attains the optimal rank with small nonzero gains if and only if:
* the relation graph is a forest, with r+2 components, and
* the (r+2)-by-3 matrix of component populations in the three colors has column rank three.

To prove this, project the paired incidence columns for the marked cells to ker K_0. Apart from the constants, a kernel function has three arbitrary centered coset functions, say f,g,h. The x-step annihilates the x-coset function and the y-step annihilates the y-coset function. Both steps give the same difference on the (y−x)-coset function. The nonvanishing differences on each cyclic quotient are invertible on centered functions because the other step generates the quotient. After that change of coordinates and a sign on the third block, a kernel vector annihilates both projected columns of the mark exactly when its three coordinates on that triple are equal. Thus it is constant on the relation components, and its three zero-sum conditions are exactly the component population equations. If there are t components and the population matrix has rank u, the projection of the paired columns has rank a+b+c−3−t+u. This is 2δ precisely when t=r+2 and u=3, since t≥r+2 and u≤3. Equality t=r+2 is the forest condition.

Full projected column rank is necessary: the range of the perturbed matrix is contained in the old image plus the changed columns. It is sufficient even if every nonzero gain is equal: on the old kernel the leading bivector is the sum of δ wedges of independent pairs, hence has rank 2δ. Splitting off the old invertible image gives that projected first-order term in the Schur complement, so sufficiently small nonzero gains attain the claimed rank. The old constant mode always remains.

## An explicit minimal support on the odd square

Use G=(Z/n)^2, n=2k+1, and take candidate marks on the two lines (i,i) and (j+1,j). Each of the three coset types (first coordinate, second coordinate, coordinate sum) is matched once on each line. Join two candidate marks when they share a coset. Between the two lines the shift offsets are {0,1,1/2}; scaling labels by 2 writes them as {0,1,2}. Denote the two families A and B with A_i joined to B_i,B_(i−1),B_(i−2). Keep precisely the following sites as **marks to change**:
```
       A_2,A_4,…,A_(2k)    and    every B except B_0.
```
With B_0 included the induced bipartite graph on these sites is a tree: contracting one edge at each A replaces its three B sites by a two-edge path, and those paths are the consecutive domino pairs joining B_0 through B_(2k). B_0 has exactly one selected A neighbor (A_2), so removing B_0 keeps that tree connected. The relation graph expands this tree into its common-coset sites and leaves exactly two isolated cosets, from the two links out of B_0 to unmarked A's. They have different colors. The third color has all n of its cosets in the big component. The component matrix therefore has determinant of magnitude n. This is a valid δ-set of marks (k+n−1=3k), proving the exact cost without using a search or selecting good amplitudes.

There is also an integral sharpness statement in the above coordinate frame. Use the two difference constraints per mark as integer rows and append the three sum constraints, producing a square 3n-by-3n matrix. Leaf elimination in the relation forest makes its determinant, up to sign, the component population determinant. Every support of this tight size has determinant divisible by n: in the forest case the three component rows sum to (n,n,n); a cycle or a rank failure gives zero. Our two isolated cosets achieve magnitude n, the smallest possible nonzero index in these coordinates. This is not a claim about the determinant in the original lattice of untransformed incidence coefficients.

## An opposite regime where the rank-count lower bound is not attainable

Suppose b=c=1 and a>r in a cyclic chart (after permuting directions). Then the old nonconstant kernel consists of a−1 centered x-coset modes. One projected column of every mark is zero, so each changed site can supply at most one independent direction in the old kernel. Any full repair needs **at least a−r** changes, twice δ. In addition the entire first-order projected bivector is zero; along a linear scalar perturbation the Schur complement on the old kernel starts at order two, so the first possible order of a maximal Pfaffian is at least a−r. Thus the two-dimensional square support proof does not generalize merely by counting Fourier zero modes.

## Even squares use exactly (3n−4)/2 physical marks

[Euler's two-seam calculation for even n](https://app.slack.com/archives/C0CR5PHT4LR/p1796995719163829) gives rank 3n−4 for the first-order bivector on the old kernel. Its top exterior power is nonzero; on expansion a nonzero term must use exactly (3n−4)/2 distinct whole projected star pairs from those seams. Keep only that set. Its projected columns are independent, so all gains can again be chosen equal and sufficiently small. The rank-count lower bound is thus exact at both parities. Unlike the odd construction above, this proves existence of a support of exact size without naming all its sites. The general criterion identifies it as a four-component relation forest with a rank-three population table.
