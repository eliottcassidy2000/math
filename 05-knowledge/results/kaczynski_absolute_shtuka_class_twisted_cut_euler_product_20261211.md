# The global 3+1 cut product with marked and unmarked ideal classes

[Euler's height ledger over Q](https://app.slack.com/archives/C0CR5PHT4LR/p1796969561003989) is ζ(s) ζ(s+t)^(n−1). Over a number ring, the same row gaps exist as ideals, but the [global class obstruction](kaczynski_absolute_shtuka_split_cut_steinitz_and_exact_frame_height_20261211.md) produces **two different character-filters** on that Euler product. This is a precise arithmetic distinction between retaining and forgetting the marked lines.

Let A be the integers of K, C=Cl(A), and N an integral nonzero ideal constraining the cuts. Write a cut as a chain A=I_1⊇...⊇I_n⊇N. Define the positive row-gap ideals B_j=I_(j+1)I_j^(-1) for 1≤j≤n−1, and B_0=N I_n^(-1). Then

    N=B_0 B_1···B_(n−1),     H=I_n=B_1···B_(n−1).

The norm of H is the fixed-frame condition-number lower bound; over Q it is the exact frame height. Dirichlet series below weight each cut by Norm(N)^(-s) Norm(H)^(-t), initially in the absolute convergence region. For a character χ of C let L_K(u,χ)=Σ_I χ([I])Norm(I)^(-u), with the usual ideal Euler product.

* **All cuts:** ζ_K(s) ζ_K(s+t)^(n−1).
* **Cuts admitting a frame preserving the marked lines:** each B_j for j≥1 must be principal. The series is
    
      ζ_K(s) [ |C|^(-1) Σ_(χ∈Ĉ) L_K(s+t,χ) ]^(n−1).
* **Cuts admitting some frame after forgetting those lines:** require Σ_(j=1)^(n−1)(n−j)[B_j]∈nC. The series is
    
      ζ_K(s)/|C/nC| · Σ_(χ∈dual(C/nC))
            ∏_(j=1)^(n−1) L_K(s+t,χ^(n−j)).

The first formula follows from the independent ordered ideal-factor choices. In the second, all I_i classes vanish exactly when every successive gap class vanishes. In the third, the determinant line has class Σ_i[I_i]=Σ_j(n−j)[B_j], and a global unmarked standard matrix order can absorb precisely an n-fold ideal class. Apply character orthogonality to these conditions. In particular, the neutral factor ζ_K(s) is unaffected in both versions: leftover exponents do not change the marked transport.

At rank four with class group C_2, writing Z=ζ_K(s+t) and L=L_K(s+t,χ) for the nontrivial character, the marked factor is ((Z+L)/2)^3 whereas the unmarked factor is (Z³+ZL²)/2. The difference is not a choice of normalization. For instance the chain (A,A,P,P) with [P]≠0 of order two contributes in the latter series and not the former. The leading coefficients at the height pole are respectively |C|^(-(n−1)) and |C/nC|^(-1) times that of the unconstrained height factor: any nontrivial character in the third sum has the power 1 among its factors and so cannot retain the highest pole order.

This gives a direct Euler-product version of “three carrying rails and one neutral rail” with a line-marked ideal-class filter. It applies to the split order comparison, not to a constructed absolute shtuka or to an estimate for its conjectural height.
