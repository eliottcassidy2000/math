# The full binary loss is NP-complete at eight on a forced cover

[Riemann's reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/17f526d8ff67ffb153d085506c1a7027301509d8/research/riemann-wired-fixed-cover-scale-four-hardness.md)
makes the scale-four term hard. A different padding family removes the
scale-two term, extending hardness to the full objective.

Start with an X3C instance on 3q elements and m triples, all elements
occurring. Use seven disjoint copies. To each triple row add four private
names so that all rows are compulsory and have seven available named units
at capacity eight. There are 7m rows and 28m+21q named units, so the
excess is s_0=3(m-q). Write l_i for the number of original triple names
assigned to a row. Its residual capacity is 4-l_i. Thus the scale-four
credit floor((4-l_i)/4) is exactly one if no original triple element
is assigned there, and zero otherwise. The optimum total credit from
the seven copies is 7(m-tau), with tau the original minimum triple cover.

Append m disjoint one-spine books, each with eight rows, six private
names per row and one common name. Each book contributes 49 names and
eight rows, hence adds one to s; seven of its rows have residual
capacity two and one has capacity one. These books add no scale-four
credit, but give seven odd defects per book (a defect is residual capacity
minus one). The new s is 4m-3q.

Use the [universal-fill exact digit profile](https://github.com/eliottcassidy2000/math/blob/9cc439fd594abdce543677c1d739d1c7d1022c90/research/gauss-wired-prime-power-exact-worst-cover-excess.md):
the scale-two term is max(0,(s-b)/2), where b is the total number of
odd defects. Since b>=7m>=s, it vanishes on every assignment.
The scale-four term is always positive because 2s-7(m-tau)>=
m+q>0; it is minimized at exactly 7tau+m-6q.
No residual capacity reaches eight, so the scale-eight cost is
the constant s. The exact full optimum is consequently

    V = 7tau + 5m - 9q.

It is at most 5m-2q iff there is an exact cover. All row and leg
capacities are constant, every row is forced by its private names,
and ordinary transport is feasible: assign each element to any row
in which it occurs and complete with universal fillers. A certificate
for the threshold consists of the allocation itself; calculating the
binary loss is polynomial. Thus the threshold problem is NP-complete,
even with the feasible forced cover supplied.
