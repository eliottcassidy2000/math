# Petersen completions intersect only in closed stars or pentagons

Use the [marked Petersen atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md), the [unique hexagon completion](https://github.com/eliottcassidy2000/math/blob/7e199ef5357e7eb098ade1f325feb68876d931ae/research/moore-petersen-completion-and-chordfree-pentagon-star.md), and the [marked midpoint dictionary](https://github.com/eliottcassidy2000/math/blob/870abfaa43bfcc820a78e9e950f32af5aeab6bf8/research/hoffman-singleton-optimal-read-prefix-four-site-midpoint-dictionary_20261215.md). This classifies the intersection register for Petersen subgraphs, not optimum read banks. No extra assumption on the putative degree-57 graph is made.

## Closure under named midpoints

The vertex set of an induced Petersen in a diameter-two Moore graph contains the actual common neighbor of every nonadjacent pair it contains, since that neighbor is unique in the host and Petersen already supplies it. So intersections inherit this closure. A nonempty closed subset induces a connected graph of diameter at most two. If its shortest cycle has length at least six, take vertices three steps apart on the cycle: a path of length at most two gives a shorter cycle, a contradiction. Without a pentagon, the subset is therefore a tree of diameter at most two, hence a star (including a vertex or an edge).

If a closed subset of a Petersen graph contains a pentagon and one more site, it contains the whole Petersen. The five outside vertices form another pentagon matched to the first: each vertex on the first supplies one attachment, and a vertex cannot receive two without a triangle or square. An outside site x matched to p_i has as its two outside neighbors the unique common neighbors of x with p_(i+2) and p_(i−2); those common neighbors are distinct because the two p-sites are adjacent. They are therefore forced by closure. Repeating around the other pentagon proves the claim. Consequently the only proper intersections are empty, vertex, edge, two-edge path, three-leaf star, and pentagon.

## Local incidence and deficit

Through a marked pentagon, different Petersen completions have disjoint outside halves. Each uses one outside neighbor of any fixed vertex of the pentagon, so at most d−2 copies can contain that pentagon in degree d. When every host hexagon has a Petersen completion, every pentagon attains d−2: there are twelve pentagons and ten hexagons per Petersen, and the [Moore cycle counts](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md) give 12/10 times the hexagon count equal to (d−2) times the pentagon count. More generally the sum over pentagons of their local shortfall from d−2 equals 6/5 times the number of uncompleted hexagons. This is an exact defect accounting; it does not give a nonzero defect in degree 57.

## Hoffman–Singleton: exact intersection profile without a pair-of-copies search

The [three-transposition return](https://github.com/eliottcassidy2000/math/blob/e20b3d078f3a96858335993ccb6b294d99c555b1/research/hoffman-singleton-three-branch-holonomy-five-observations.md) gives 525 copies, all hexagons completed, and exactly three copies through any marked three-leaf star (its center and three branches specify the return). Each pentagon lies in five copies by the preceding argument. The host pentagon counts through a marked edge, path of length two and vertex are 36,6,126 respectively, from closing a nonbacktracking three-edge path through the prescribed mark. In Petersen the corresponding counts are 4,2,6. Thus the host numbers of copies through a marked edge, two-edge path and vertex are respectively 45,15,105.

Fix a Petersen copy P. In order from largest intersections downward:
- Pentagon: P has twelve pentagons and each has four other completions, giving 48.
- Three-leaf star: P has ten and each has two other completions, giving 20.
- Two-edge path: 30 paths each have 14 other completions; subtract 5 per pentagon intersection and 3 per three-leaf star, giving 120.
- Edge: 15 edges each have 44 other completions; subtract 5 per pentagon, 3 per star, and 2 per path, giving 120.
- Vertex: ten each have 104 other completions; subtract the contributions by sizes of the larger shapes, giving 120.
- Disjoint: the remaining 96.

The unordered pair counts for these six shapes in the same order are 12,600; 5,250; 31,500; 31,500; 31,500; and 25,200. They sum to binom(525,2). The argument does not assume transitivity on copies. It separates the marked intermediate neighbors from planar or arithmetic interpretations; it neither solves the conditional Moore existence problem nor transfers a Petersen copy to a geometric surface.
