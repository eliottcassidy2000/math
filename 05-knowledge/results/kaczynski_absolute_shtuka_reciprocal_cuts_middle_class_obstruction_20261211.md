# Reciprocal cuts: only the middle gap can obstruct an unmarked frame

[Euler's rank-four adjoint cut](https://app.slack.com/archives/C0CR5PHT4LR/p1796969783353509) gives paired outer gaps and an unpaired middle gap. Over a number ring this has an exact class-group consequence: in **odd rank every reciprocal cut has an unmarked frame**; in **even rank the middle gap alone controls the obstruction**. This transfers the principle of keeping the marked involution and the unreduced comparison from the [Bogo–Li reciprocity result](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/bogo-li-pi17-partial-hasse), not the Hasse-polynomial theorem itself.

Use the [global split cut model](kaczynski_absolute_shtuka_split_cut_steinitz_and_exact_frame_height_20261211.md) over a number ring A, with labeled line ideals A=I_1⊇...⊇I_n, consecutive gap ideals B_j=I_(j+1)I_j^(-1), and height ideal H=I_n. Equip K^n with an antidiagonal pairing (signed antidiagonal in the alternating even-rank case). The dual of L=⊕ I_i e_i has i-th line ideal I_(n+1−i)^(-1). Its endomorphism order is the adjoint of End(L). Since two such numbered line lattices have the same order iff all their corresponding ideal ratios are one common ideal, invariance under adjoint is exactly

    I_i I_(n+1−i)=H   (all i),

or equivalently B_j=B_(n−j). Thus the dual comparison is L^#=H^(-1)L, expressing the pairing's actual value ideal; principal generation of that value ideal is a further condition if one needs a scalar-labeled perfect pairing on L itself.

## The arithmetic effect of the pairing

Write C=Cl(A) additively. A cut is unmarked-conjugate to the standard matrix order iff [det L]∈n C.

* For n=2m+1, put P=B_1···B_m. The reciprocal condition gives H=P² and I_(m+1)=P. Hence det L=H^m P=P^n. The unmarked condition is automatic, even if no diagonal marked frame exists.
* For n=2m, put P=B_1···B_(m−1). Then H=P² B_m and det L=H^m. The unmarked condition is equivalent to m[B_m]∈2m C, or [B_m]∈2C+C[m], where C[m] denotes elements killed by m. The paired gaps make no contribution to this obstruction.
* In both parities a frame preserving every marked line exists iff every independent gap is principal, the stronger test from the split model.

For example at rank four over a class group C₂, m=2 means C[m]=C and the unmarked obstruction vanishes for all reciprocal cuts. At rank six over C₂, m=3 gives C[m]=0, and the middle gap must be principal. Thus an exact reciprocity can kill the unmarked obstruction in one rank while leaving it alive in another; neither conclusion follows from determinant size alone.

## The paired Euler product

Let N prescribe the cut budget and B_0=N/H be the unused level ideal. Give each cut weight Norm(N)^(-s) Norm(H)^(-t); set u=s+t. In odd rank the unrestricted and unmarked series are both ζ_K(s) ζ_K(2u)^m. In even rank the unrestricted series is ζ_K(s) ζ_K(2u)^(m−1) ζ_K(u). For the unmarked series replace the last factor ζ_K(u) by

    (1/|G|) Σ_(χ∈dual G) L_K(u,χ),    G=C/(2C+C[m]).

For the marked series, in either formula replace every height factor ζ_K(v) by the principal-ideal series |C|^(-1)Σ_(χ∈dual C)L_K(v,χ); the neutral level factor stays unchanged. Paired gaps contribute 2u, the middle gap contributes u, and the residue-class filter reads only the unpaired obstruction. This is an exact rank-parity test inside the split integral model; it neither constructs an absolute shtuka nor identifies the model with the Hasse family.
