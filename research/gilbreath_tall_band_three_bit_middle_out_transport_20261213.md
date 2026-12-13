# A middle-out tall Lucas seam needs exactly three bits of transport

[Hadamard's fixed-start decoder](https://github.com/eliottcassidy2000/math/commit/4aa7b24b43ac5eb1cc44db647ec933514d66261a)
uses two state bits (f,p) for a tall equal-length band. That
answers the one-way question. If a finished middle block
must support arbitrary raw completions on both sides, its
minimal reusable summary is different: **three bits are
necessary and sufficient as soon as the block has at least
two complete gap steps and at least one available gap on
either side.** One complete gap needs two.

For a gap with left and right AND marks (L,R), the update on
column (f,p) in F₂² is the matrix

    M(L,R) = [[L,R],[0,R]].

For a finished middle block retain the ordered product of its
gap matrices. It is upper triangular over F₂, so just three
entries are needed irrespective of depth, gap sizes or the
number of future products. Adding a gap on the high-index
side left-multiplies this matrix; adding one on the low-index
side right-multiplies it. Close with initial column (1,1),
first-coordinate output, and the separately read common core.

## The register supports raw reads as well

Let J=[[1,1],[0,1]] and D(L,R)=diag(L,R), so M=JD.
Within one gap, each raw left bit b contributes D(b,1)
and each raw right bit b contributes D(1,b); the diagonal
factors commute. Thus for a left multiplication read the
raw factors first and apply J last. For a right multiplication
apply J first, then read the raw factors. These are exactly
the two traversal orders of the same matrix seam. Both
orders use only the three stored matrix entries; the chosen
schedule tells which side and which factor is being read.
The common core is a final Boolean guard, not a fourth
entry of the reusable gap-transport matrix.

## Sharp separation of the seven possibilities

The four one-gap maps are 0, E=diag(1,0),
F=[[0,1],[0,1]], and J. The idempotents E and F can persist
for any length. Products EF, JF and EJ are the other three
nonzero singular upper-triangular matrices; each is attained
already at length two. For lengths ≥2 left multiplication
by J permutes the six singular matrices, including zero,
so all six continue to be attainable at every length.
For a fixed length k the only invertible possibility is
J^k. Hence there are exactly seven distinct maps for each
fixed k≥2, or eight if length parity is not specified.

They are distinguishable by real gap completions: a single
preceding gap sends (1,1) to any vector in F₂². A single
following gap E reads its f-coordinate, and F reads its
p-coordinate, via the same first-coordinate output. For any
two different matrices some entering vector and some
coordinate distinguish them. Set the entire core to one.
The test uses the same numbers of raw gap steps on each
side for both matrices, so neither the endpoints nor
length information replaces the hidden third bit.

In particular EF is nonzero but FE is zero. The raw
two-bit state can be right for every one-way execution while
a two-bit summary of a middle block is impossible: the
arbitrary incoming state still has to act through it.
This is a finite continuation theorem, not a proof of entry
to a tall cap-three band for actual prime cones.
