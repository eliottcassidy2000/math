# Moving the Chan–Pak mark exposes one new path-cover moment per fork

Let h_b(T) count partitions into b labeled directed paths, allowing empty paths, and set h_0=0 for a nonempty tournament. Write the [fixed-mark register](https://github.com/eliottcassidy2000/math/blob/76dbda768c2dce81062146f1e911d59836532f19/research/hadamard-chan-pak-bilateral-tower-persistent-count-windows.md) at order b as (H,I,O,W,E,S,P). Now E,S mean that the path containing v ends or starts there. All coordinates count b-path partitions; P is measured on T−v. A subscript − or + denotes order b−1 or b+1.

Right-append a vertex y dominated by the entire old core (R0), or dominated except that y→v (R1). Keeping the old mark gives
```
R0: (bH, (b+1)I, bO, (b+1)W, (b−1)E, bS, bP)
R1: (bH+I−E, (b+1)I−bP, bO+W, (b+1)W,
     (b−1)E+bP, bS−bP_−, bP).
```
There are b paths where a terminal y can go, except the forbidden slot at v. A nonterminal y must immediately precede v, equivalently adding all incoming arcs into v before deleting y. With v an endpoint, appending y to one of the other b−1 slots keeps v an end. Appending y,v to any of b paths on T−v accounts for the new v-ends. The v-starts only lose placements when v was a singleton; there are b P_− of those. Left operations follow by reversing arrows.

Moving the mark to y instead:
```
R0: (bH, bH, bH_+, bH_+, bH, bH_−, H)
R1: (bH+I−E, bH+I, bH_+−O, bH_+, bH−E, bH_−+S, H).
```
The fully relaxed y splits one of b paths into two, giving b H_+. The prohibited splice v→y is exactly the old outgoing-relaxed cover O: remove y, allow the join immediately after v, and retain its slot. Ending a path at y gives bH minus the forbidden v-ending slot in R1. Starting at y either uses y alone (b H_− choices) or immediately follows it with v in R1. Thus exactly one higher moment appears, not an arbitrary new register.

## A physical hierarchy of exact, unsigned reads

Repeat a two-vertex fork: first append a sink and move the mark to it; then do L1 with that mark fixed for this rung. Its effect on unmarked moments is
```
h'_b = b² h_b + b(h_(b+1)−h_(b−1)).
```
The minus sign is a counting correction, not a signed construction. Each fork is a physical pair of vertices. At rung j, the Hamilton-path count contains j!·h_(j+1) plus a fixed linear combination of h_1,…,h_j: the unique way to reach the top index is to ascend at every factor. Consequently two cores agreeing through order d cannot be separated by the Hamilton count before fork d but *are* separated there if their h_(d+1) differ. If all fork outputs agree then the entire ordered cover sequence agrees. For finite cores, h_b is a polynomial in b: the coefficient of binomial(b,k) is the count of k labeled nonempty paths.

Example: the 41/43 fixed-mark twins have h_2=416 and 424. With the old mark carried they stay two apart; if the mark is moved by the fork, their next counts are 457 and 467. This gives a repeatable way to expose differences that a fixed mark cannot see, not a proof that the resulting counts cover all odd targets.

Independent subset-convolution replay verifies 13,176 fixed- and moving-mark moment identities on all labeled cores of orders 2–5 at moments 1–3.
