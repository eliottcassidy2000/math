# Exact reserve for frozen tournament extensions: Pascal coefficients and ordered partitions

The [finite-horizon integer tournament lift](https://github.com/eliottcassidy2000/math/commit/65f31d3e1c2ed448daaec478da3466f4a59b3f38) used a large reserve. Here is the exact reserve of an already frozen positive boundary c=(c_0,…,c_(n−1)). At every step an adversary requests all new tournament edge signs and any new raw residue modulo M; nothing old can move. The adversary's later requests may depend on earlier choices.

Define U_0=1 and U_t=1+Σ_(k=0)^(t−1) binom(t,k) U_k. For L≥0 put
    B_t(L)=1+M Σ_(k=0)^(t−1) binom(L+t,k) U_k.
Empty sums give B_0(L)=1.

**Exact criterion.** A boundary sustains t≥1 full online steps iff, for every depth j (L=n−1−j),
    c_j ≥ B_t(L) + Σ_(i=j+1)^(n−1) binom(i−j+t−1,t−1) c_i.
For t=0 the sole condition is positivity. In particular the last or apex entry must be at least 1+M(U_t−1). The exponential generating function of U_t is e^x/(2−e^x); for t≥1 these numbers are twice the ordered Bell numbers. With M=1 the sharp apex reserves are 1,2,6,26,150,1082,…, not merely t+1. When there is just one old vertex they are attained outright. In a larger chart the inequalities can be met from the deepest entry upward while also enforcing arbitrary prescribed residues as in the orientation lift.

**Proof by backward viability.** At the next step the new boundary has c'_n=y>0 and c'_j=c_j+σ_j c'_(j+1). The new raw height c'_0 is an integer constant plus or minus y. Assume the exact criterion at t−1, writing a_(t−1,d) for the coefficients of lower boundary entries there. When checking the inequality for c'_j, its worst case is the minus sign at j and all plus signs below it. Indeed all coefficients are nonnegative, and every positive lower boundary entry is at most c_i+…+c_(n−1)+y, with simultaneous equality in that plus chart. Any viable y must satisfy y≥B_(t−1)(0). For each j, the indicated worst sign chart gives a decreasing linear constraint on y. Covering *all* M raw residues in that chart requires it to allow y at least up to B_(t−1)(0)+M−1, because an interval of fewer than M integers cannot cover the residues. This supplies a necessary inequality separately at every j.

Conversely if every such worst inequality allows that upper endpoint, choose the appropriate y among the M consecutive integers beginning at B_(t−1)(0). For any requested signs, all the lower entries satisfy the same plus upper bounds and the t−1 constraints follow by induction upwards from y. This proves positivity and viability together, and gives an online decision rule. The coefficient of c_(j+d) in the worst inequality is a_(t,d)=1+Σ_(s=1)^d a_(t−1,s), with a_(0,s)=0. Thus a_(t,d)=binom(d+t−1,t−1). The constant term is
    B_t(L)=B_(t−1)(L+1)+binom(L+t,t−1)[B_(t−1)(0)+M−1].
Substituting B_(t−1)(0)+M−1=M U_(t−1) and unrolling yields precisely the stated Pascal sum. At L=0 it gives the recurrence for U. Multiplying that recurrence by x^t/t! and summing gives the stated exponential generating function.

Independent finite minimax over 1,650 small boundaries, horizons, and moduli gave the criterion exactly. This counts the reserve for the sign-selector, not a Chan–Pak path-count selector or occurrence among primes.
