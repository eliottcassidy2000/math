# Three compatible elliptic copies and an exact model for two-colour sockets

This follows the [genus-three rank-two example](../mazur_rank_seed_hyperelliptic_20261130/)
and separates generic two-colour pairings from the actual tournament
presentation model. The rank-three starting family is published.
The rational pullback obstruction and the all-order blue gate count
are derived below. No unbounded-rank or Chan–Pak conclusion is claimed.

## 1. Grow to three copies of E₆; squaring the parameter does not grow them again

Set E₆: y²=x³−36x and
~~~
D(t)=(t⁴+1)(t⁴−6t²+1)(t⁴+6t²+1)
    =t¹²−33t⁸−33t⁴+1.
~~~
The published [Halbeisen–Hungerbühler–Shamsi Zargar family](https://doi.org/10.2989/16073606.2022.2058435)
has exactly rank three over Q(t) for y²=x³−(6D(t))²x.
Thus the smooth genus-five curve C: w²=D(t) gives **three compatible
copies of the very same E₆** as last session, via the Hom(Jac(C),E₆)
dictionary. The distinction is no longer simply geometric splitting:
all three maps and the twist are over Q. Some renderings of the
paper misrender signs in the expanded polynomial; the factored
product fixes them.

Test the first simple growth operation: replace t by a square.
With s=t², the two halves under the sign involution give
~~~
Jac(w²=D(t²))  ~_Q  Jac(w²=D(s)) × Jac(v²=sD(s)).
~~~
Indeed the two double quotients use (s,w) and (s,tw), respectively;
their pullbacks span complementary differential eigenspaces and
their genera sum to 11. (Here and below models denote smooth
projective curves.) Thus a fourth E₆ must come from the genus-six
factor B: v²=sD(s). On B, reciprocity sends (s,v) to
(1/s,v/s⁷). Its two lifts modulo the hyperelliptic involution give
genus-three quotients
~~~
u=s+1/s,  V_±=v(s±1)/s⁴,
B_±: V_±²=(u±2)(u²−2)(u²−8)(u²+4).
~~~
The minus coordinate transforms with sign under the first lift,
and is invariant under its product with the hyperelliptic involution.
The squared identities follow from D(s)/s⁶=(u²−2)((u²−2)²−36).
The two differential eigenspaces again split the Jacobian over Q.

At the common good prime 5, both B_± have power traces 0,−6,0 in
degrees 1,2,3. Exact point enumeration and Newton identities plus
the genus-three functional equation give
~~~
L_5(T)=1+3T²+15T⁴+125T⁶.
~~~
The E₆ polynomial is 1+2T+5T². Division leaves (32−16T)/25, so
neither quotient can admit E₆ as a Q-isogeny factor. Good reduction
would force the Frobenius factor to divide its polynomial. Therefore
~~~
rank E₆^(D(t²))(Q(t)) = rank E₆^(D(t))(Q(t)) = 3.
~~~
This is a proved failure of one growth step, not a statement about
other quadratic pullbacks. A useful next search is to vary the
two branch values on the s-line: the new part for
Q(s)(√((s−a)(s−b))) is the Jacobian of
v²=(s−a)(s−b)D(s), after removing square factors. Finite-field
divisibility is an inexpensive necessary screen for a fourth
copy, not a sufficient certificate. It targets the complementary
factor, instead of searching again for the three old points.

## 2. What all odd-socket boards have in common

Use a labeled socket set partitioned into vertex fibers of sizes d_i,
each odd. A line is a perfect matching pair of sockets; a loop consumes
two, not one. With S=Σ_i d_i, a pairing exists exactly when S is even,
i.e. there are an even number of odd fibers. With independently
chosen blue and black colors there are 2^(S/2)(S−1)!! socket matchings.
At the vertex level **every** two-coloured multigraph with the specified
degrees, loops counted twice, occurs. In fact, for given edge
multiplicities e_ij^c per color c, its number of labeled lifts is
~~~
   ∏_i d_i! / [ ∏_(i<j,c) e_ij^c! · ∏_(i,c) 2^(e_ii^c)e_ii^c! ].
~~~
Temporarily label parallel edges and distinguish the two incidences
of each loop. Assign the resulting incident ends bijectively to
the sockets at each vertex. Forgetting the temporary labels and
loop directions gives the denominator. This is an exact count
with named vertices; forgetting vertex labels is another quotient.

**Arithmetic correction.** The proposed sums are **87 and 59**.
The first seven entries are the bucket totals for fifteen odd
capacities of sizes 1, 3, 5, 7, 9, 13 and 21. A singleton boundary
vertex gives 88 sockets. Taking one representative of each size and
adding the same boundary gives 60. The old reading of 88 omitted
this extra socket. The separate [count of 88 self-converse classes
at order seven](../seven_vertex_tiling_gaps_paley_flags_20261130/README.md)
counts classes. [Torsion rows, exact sums and matching projections](../hopf_pullback_socket_metagraph_20261130/SOCKETS.md)

## 3. An intermediate model remembers the symmetry, not yet the tournament

Suppose an axis involution tau preserves or exchanges whole fibers.
Let F be its fixed socket count and B its number of two-cycles
(S=F+2B). Require the partner involution phi to commute with tau,
have no fixed sockets, and not pair a socket with its tau-mate.
Color a line blue iff it has tau-fixed endpoints. Fixed sockets
must pair with fixed sockets. The remaining tau-orbits must pair
in distinct pairs of two-orbits, with two choices of alignment.
Thus for even F and B the number of possibilities is
~~~
(F−1)!! (B−1)!! 2^(B/2)     (with (−1)!!=1),
~~~
and otherwise it is zero. This counts pairings on given named
sockets with tau fixed, not unlabeled colored multigraphs.
If tau stabilizes an odd fiber, the fiber has an odd number of
fixed sockets, hence odd blue degree. An exchanged fiber has none.
All black lines occur in two-line tau-orbits. In the converse
quotient, a vertex from two exchanged fibers has odd black degree
(the original degree of either fiber); a stable fiber contributes
half its old black degree. These statements allow loops throughout.

The tournament model meets these constraints for a particular reason.
Sockets are orientation words on the m=(n−1)(n−2)/2 unlocked
coordinates of the fixed Hamilton path. Tau reverses tile positions;
phi complements **every** bit. They commute and at least one
coordinate is axis-fixed for n≥3, so tau phi has no fixed word.
But the number of possible symmetric matchings demonstrates why
these necessary constraints do not reconstruct the model: even
with the same sockets, axis symmetry, and class partition, one may
arbitrarily re-pair the tau-fixed sockets. What rules that out is
the actual bitwise complement. Likewise tournament fibers are
exactly the orbits of valid changes of Hamilton-path viewpoint:
relabel along any directed Hamilton path and re-encode. Two
words belong to the same fiber iff this rerooting works, since
an isomorphism takes their reference paths to directed Hamilton
paths. An arbitrary odd partition need not arise this way.
The stronger data are therefore **the coordinate operator and
the rerooting relation**, not just the two degree parities.

## 4. A comparison object and a distinguishing tournament invariant

**Odd binary necklaces.** Take all binary words of odd length l,
fibers=orbits under rotation, tau=reflection, phi=bit complement.
This obeys the same symmetry and parity setup. Every orbit size
divides l, hence is odd. Complement changes weight from w to l−w,
so there are no loops, even after folding by reflection. In a
reflection-stable necklace of orbit size d, reflection acts on
rotation coordinates by j↦a−j. There is a unique solution of
2j=a mod d, so every such fiber has *exactly one* blue socket.
This gives a clean natural board in the same generic class,
with blue a perfect matching of the achiral necklace vertices.

**Tournament gate.** The transitive fiber has exactly one socket.
Complementing it joins it to the known
[tribonacci partner R_n](../session207_degree_three_metagraph_20261106/PROOF.md),
which points consecutive edges upward and all other edges downward.
Let h_j be its Hamilton-path count (h_0=1); the prior interval-pack
formula gives generating series (1−z²)/(1−z−z²−z³). For n≥4,
the automorphism group is trivial: all score equalities involve
classes of size at most two, and an automorphism group of a
tournament has odd order. Order reversal is therefore its unique
anti-isomorphism to itself. I obtain the exact blue socket count
~~~
blue sockets of R_n = h_(floor(n/2)+1),    total sockets = h_n.
~~~
Proof. A Hamilton path fixed by reversing its order and reflecting
every vertex is determined by its first half. Put k=floor(n/2).
That half uses one vertex from each reflection pair. Between
distinct pairs every cross-half arc goes from the right half to
the left half, so the path makes a right run then a left run.
The center/seam test says: if the left run is nonempty it ends
at the largest left vertex k−1; if the path is all-right it
cannot end at the mirror of k−1. In the former case, the only
way to end at k−1 is with an increasing consecutive suffix
j,j+1,...,k−1: trace predecessors backwards, since all larger
vertices are already in the end segment. The right run is then
the reflected reverse of an arbitrary path on the lower prefix
of size j. The all-right options are reflected reverses of
paths on k vertices whose first vertex is not k−1.

For the bijection with paths on R_(k+1), send the former case to
a path starting with the extended suffix j,j+1,...,k and
followed by that lower-prefix path. Send the latter to a path
starting with k, followed by the reflected reverse. These
exhaust R_(k+1): if k has a predecessor it is k−1, and backwards
predecessor tracing again forces an increasing suffix from the
start of the path until k. All seams just used are valid by the
rule on nonconsecutive arrows.

This puts blue degrees 3,5,9,17,31,57,105,... on the transitive
gate's partner as size grows (each repeated at two successive sizes).
The necklace contrast is absolute: every blue degree there is one.
Both constructions satisfy the same general odd-socket and
reflection axioms. The concrete difference comes from the allowed
rerooting moves. On the rank side the analogous warning is that
three involution eigenspaces do not imply three new copies of
the desired elliptic curve: the actual operators on those spaces
have to be checked.

Replay: [check.py](check.py), [receipt](receipt.txt).
