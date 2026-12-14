# Three-vertex covers can require exponentially large irreducible layers

The [heterogeneous pair parity law](https://github.com/eliottcassidy2000/math/commit/657c645efdfe495ac6d9b413a0337b46818d4d07) says every graph multicover splits into layers of degrees one and two. The analogous assertion for triples fails even for unweighted, simple, 3-uniform hypergraphs arranged in a bounded-width strip. The mechanism is the same Fibonacci addition that generates the Zeckendorf staircase, but here a recurrence is locked by a terminal equality and becomes a denominator, not a count of representations. Large denominators at rank three are classical; see [Chung–Füredi–Garey–Graham](https://fanchung.ucsd.edu/mypaps/fanpap/103_fraccoveringnumber.pdf). The construction below controls the **first multiplicity attaining the fractional bill**, which is an integer multiple even though the bill itself has no denominator.

## Fibonacci strip

Use nonnegative marks x_i,y_i, i=1,...,n, with n≥3. Give every row demand m in the following support list:
```
{x_i,y_i}       for every i
{x_1,y_2}
{x_i,x_(i+1),y_(i+2)}    for 1≤i≤n−2
{x_n}.
```
There are 2n rows. Make each row size three by giving it private padding sites (n+3 in total). Price each site by its incidence degree, plus one extra on each pad. The objective is the sum of row sums plus the total pads, so the fractional lower bound is 2nm and equality forces zero pads and every row tight.

Tightness yields y_i=m−x_i, x_1=x_2, x_(i+2)=x_i+x_(i+1), x_n=m. Hence x_i=m F_i/F_n, F_1=F_2=1. These values are in [0,m], giving fractional equality for every m and integral equality exactly when F_n divides m. The first optimal integral layer attaining the fractional bill is indecomposable: if it split into smaller positive multiplicity covers, both would have to attain their own fractional bills, so both demands would be proper positive multiples of F_n.

**Remove prices exactly.** Replace any site v of positive integer price c_v by c_v ordinary unit-price clones. For every old edge, include *all* triples choosing one clone from each of its sites. Project a new cover by taking the minimum over each clone class. That is feasible for every old row (test jointly minimizing clones), and the new bill is at least the old bill in those minima. Conversely lift any old cover with identical marks on each class. Thus the entire integer and fractional price functions are unchanged; an optimal new cover has constant marks in each clone class. The final simple 3-uniform graph has exactly 7n+3 vertices. Degrees and strip width are bounded by absolute constants: order the original sites and padding in Fibonacci stages and keep all clones of each site in the same stage; each edge meets at most three successive stages, and each original site has bounded incidence.

## Any prescribed modulus

Use the same tight constraints as a gate language. A variable has its complement from a pair row; x_u+y_v=m copies v into u, and x_u+x_v+y_w=m adds u and v into w. Read the binary digits of D from the leading 1, starting with a free seed a. To double, copy the current accumulator once and add the two distinct inputs. For a 1 digit, also add a fresh propagated copy of a. Pass the seed forward via local copy gates to keep the incidence degrees bounded. Finish by pinning the output D a to m with a singleton row. All intermediate values are in [0,m] at a=m/D. Use the same private pads, degree pricing and clone conversion. Thus an unweighted 3-uniform bounded-degree, bounded-bandwidth strip on O(log D) vertices has first saturation exactly D, with all saturation demands precisely the multiples of D. D=1 is immediate, or use one singleton before padding and cloning.

This bounds what an abstract marked-stencil method can infer from row size or local width alone. The constraints in this strip **vary with the phase**: repeating the strip gives a periodically marked bank, not the family of all translates of one fixed triple. There is no claim about prime gaps or a failure of the single-motif arithmetic stabilization theorem.
