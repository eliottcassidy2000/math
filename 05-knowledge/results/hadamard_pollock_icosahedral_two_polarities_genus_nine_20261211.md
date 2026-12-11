# The 24-clock graph has two loopless sphere readings and a genus-nine lift

Starting point: [Riemann's triangle-reversal double](https://github.com/eliottcassidy2000/math/blob/11648d15796a98ae1c3dcef4b0e9c0a06ddfe7c9/05-knowledge/results/riemann_pollock_regular_tournament_icosahedral_double_cover_20261211.md). This concerns the residue register, not integral moves between Pollock witnesses.

## The two bits

Write a vertex as (sheet, antipodal axis, end), with sheet and end signs. Number the six axes by infinity and Z/5. Orient the representative end of each finite axis toward the representative on the infinite axis. The signed adjacency S between axes has zero diagonal, +1 from infinity to each other axis, and S(i,j)=+1 for j-i=±1 and -1 for j-i=±2. In the 24-clock graph the sheet always flips and the end is multiplied by S(i,j). This gives a four-sheet regular graph cover of K6. One triangle of axes has negative end holonomy and another positive: on (infinity,0,1) the product is +1; on (infinity,0,2) it is -1. Both reverse the sheet. Consequently the two bits are independent as *loop* data, not just as labels. Of the 20 triples of axes, exactly ten are positive (five through infinity and five finite).

## Automorphisms and two canonical folds

On one sheet an antipodal pair is characterized by having zero common neighbors; all other distinct pairs have two. The matching of axes across sheets is intrinsic because the corresponding two-by-two block is empty. Thus any color-preserving automorphism is given by one common permutation pi of the axes and sign changes a_i on the first sheet and b_i on the second. Symmetry of S forces b_i=eps a_i for one sign eps. The exact condition is

    S(pi(i), pi(j)) = eps a_i a_j S(i,j), i != j.

Equivalently pi either preserves every triangle sign or negates every triangle sign. For fixed pi and eps there are exactly two choices, obtained by choosing a_0 and using the equations at axis 0. There are 60 sign-preserving permutations: the stabilizer of infinity is the dihedral group of the normalized pentagon, and the action is transitive since even relabelings of five clock labels act transitively on the six cyclic subgroups they generate. Doubling on the pentagon fixes infinity and negates every triangle sign, so there are also 60 sign-reversing permutations. The full unmarked graph therefore has 480 automorphisms, of which 240 preserve each sheet.

A *loopless fold* is an involutory graph automorphism swapping the sheets and having no vertex adjacent to its partner. There are exactly two, namely swap sheets keeping the end, and swap sheets reversing every end. Here is a small exhaustive certificate, independent of the original graph enumeration. Loop over the 720 axis permutations, two eps values and two choices of a_0. Recover every a_i from the equation at 0, test the remaining pairs, and then require pi squared = 1 and eps a_i a_(pi(i))=1. A moved axis contributes two adjacent pairs in the quotient exactly when a_i=S(i,pi(i)). The resulting counts by (eps, fixed axes, adjacent pairs in the quotient) are:

    (+, 6, 0):  2
    (+, 2, 4): 30
    (-, 0, 6): 20

The adjacent-pair tally uses the origin on the first sheet: each moved axis with a_i=S(i,pi(i)) contributes two, one per end. Both loopless folds yield an icosahedron; an eps=-1 automorphism conjugates one fold to the other because b_i=-a_i.

## Exact spectral separation

On end-even functions an icosahedral fold acts by J−I on the six axes; on end-odd functions it acts by S (or −S for the other fold). Directly S²=5I: two finite rows have one contribution +1 from infinity and three finite contributions summing to −1; a finite row has sum zero on the other finite sites. Thus the spectrum of the 24-clock graph is ±5 (multiplicity one each), ±1 (five each), and ±√5 (six each). The end-odd part really is invisible to the crown-graph quotient, not just blurred by it.

## The branched surface

Take either folded icosahedral sphere and replace every triangular face by the hexagon traced by lifting its boundary twice. One traversal reverses the sheet, so all 20 faces lift to single disks; the center of each disk is a simple branch point. Around a lifted vertex the five incident face sectors occur in the same cyclic order as downstairs, so this gluing is a closed surface. Orient it by pulling back the sphere orientation off the branch centers. It is connected and has 24 vertices, 60 edges and 20 faces, hence Euler characteristic -16 and genus 9. The two loopless folds thus give isomorphic, but differently marked, sphere readings of the same graph.

Antipodal identification on the base sphere takes it to the projective plane. On the genus-nine surface it acts freely, with either choice of sheet lift, because the base antipode is fixed-point-free. Each lift reverses orientation, so either quotient has Euler characteristic -8 and is nonorientable of genus 10. Equivalently, after retaining the end-quotient only, the crown graph K_(6,6) minus matching is the one-skeleton of a degree-two branched cover of the projective plane, with ten branch centers. The plane alone does not record which lift of its antipode was used.

## What this isolates

The split-prime test for the conic and the two signs of the residue graph are different readers: the former is Frobenius acting on four algebraic roots, the latter is transport around graph walks. Equal register sizes alone do not identify them. A direct bridge would have to specify arithmetic moves on primitive integral addresses and show their composition induces the prescribed loop holonomies. The exact two-fold ambiguity above tells us which marked datum such a lift must carry.
