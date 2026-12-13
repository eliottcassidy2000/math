# Square private-tip grid shielding costs linear, not logarithmic, overhead

[The binary exterior shield](https://github.com/eliottcassidy2000/math/commit/a951b38c9f80fa03567cbebf0c78e5274efdde32)
covers missing grid pairs by independent sets, then gives
each set k+2 independent witnesses and a private supporting
triangle per incidence. Its binary row and column labels give
an O((k+2)hb(1+log h+log b)) vertex cost. The expensive side of
a row code is not the shore: each included row represents b
tips. Use an asymmetric alphabet instead.

## Asymmetric digit cover

For the A–tip missing pairs, label the h rows by distinct
base-q words of length ceil(log_q h). For each digit position
and symbol v take the independent set consisting of
- all shore-A vertices whose digit is **not** v;
- all grid tips whose row digit **is** v.

This covers every missing A–tip edge: distinct row labels
differ at a position, and one uses the tip's digit v. Each
A vertex enters q−1 sets per digit, but each tip only one.
The exact incidence cost of this part is therefore

    h(b+q−1) ceil(log_q h).

For the B–tip part use the symmetric construction with alphabet
r and cost b(h+r−1) ceil(log_r b). Include the full A, full B
and full tip set to cover the other nonedges, as before.
One copy of the witness gadget for a set S costs 1+|S|
vertices. Dropping empty sets, the extra 1 per set is at
most the total incidence cost. Taking q=min(h,b+1) and
r=min(b,h+1), for h,b≥2 the resulting overhead is

    O((k+2)hb(1 + log h/log(b+1) + log b/log(h+1))).

In particular for a square h=b=L, use one digit of length L
in either direction. The incidence cost of all sets is exactly
5L² (empty sets have zero cost); only 2L+3 witnesses per
copy are needed in addition to their incidence tips. Thus
the same induced square grid can be shielded with
(k+2)(5L²+2L+3) new vertices, with no logarithmic factor.

## A weighted lower bound for row-cover schemes

Even without repeating witnesses, fix a column and let T_i
be coordinates of sets containing row vertex A_i, and V_i
coordinates of sets containing its tip in that column.
They are disjoint for equal row, because each such shore
edge is present. For unequal rows i,j, some coordinate lies
in T_i∩V_j by the required off-diagonal cover. Thus the partial
binary strings specifying one on T_i and zero on V_i have
pairwise disjoint cylinders. Under independent bit bias p,
their masses p^(|T_i|)(1−p)^(|V_i|) sum to at most one.
The arithmetic/geometric mean inequality, then averaging
over columns, gives

    −log(p) · A − [log(1−p)/b] · P ≥ h log h,

where A and P are the total A-vertex and tip incidences in
the row-cover sets. Choose 1−p=p^b to equalize the two
coefficients. For large b the coefficient is asymptotic
to W(b)/b, where W(b) exp(W(b))=b. Indeed for x=−b log p,
the equation becomes e^(−x)=1−e^(−x/b), giving x~W(b).
This is a biased cylinder lower bound, not an unweighted
binary code bound, and is of order hb log h/log b for
this part. The trivial lower bound hb tip incidences
also applies. The column analog follows by interchanging
h and b.

For a square, any shield within the original private-incidence
gadget class also needs at least (k+2)L² new incidence tips:
each grid tip has a partner in a different row and column,
with no marked common neighbor, so it must receive at least
k+2 exterior witness incidences. This lower bound is scoped
to that gadget class, not all possible one-page superhosts.

The positive result here is a cheaper obstruction to
shape-only augmentation. It says that even a roughly balanced
large marked grid can carry a strong exterior shield at
constant-factor vertex overhead; it does not show that
near-extremizers actually carry that shield or settle #600.

**Parallel work.** [Shannon's weighted-cover result](https://github.com/eliottcassidy2000/math/commit/ab4ea964ce370540d491b8a46fed01a3b8f5e7c7) gives the same order for one coverage. [The multiple-coverage construction](https://github.com/eliottcassidy2000/math/commit/9edc753fb542308f44f3f4f75515d2e1321218f4) gives a new sharp leading arm constant on squares without repetition.
