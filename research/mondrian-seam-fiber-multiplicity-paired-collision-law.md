# A Mondrian seam can preserve every report's witness count

## Model and transfer

Use the [fixed-grid marked seam compiler](https://github.com/eliottcassidy2000/math/blob/a09543489e1f1b21127823fbb4681bceb66aa366/research/mondrian-weighted-integer-seam-fanout-and-positive-one-in-three.md) and its [complete-setting count audit](https://github.com/eliottcassidy2000/math/blob/7030ae5a10997a5a05c182e2370122b3520af5d1/research/mondrian-marked-seam-parsimonious-count-audit.md). They give one integer equilibrium per satisfying positive exact-one assignment, with low ports at 0 or 20. [Euler's projection theorem](https://github.com/eliottcassidy2000/math/blob/3b044376500d2e8c689587a87b4b1a0702b06952/research/mondrian-marked-seam-projected-height-count.md) preserves report support; a clause satisfying several literals may acquire extra selector witnesses there. Here the compilation preserves the entire vector of witness counts, including zeros.

Write E(a,b,c) for a+b+c=1 on bits. Obtain a uniquely pinned 1 and three zeros from E(T,u,v), E(T,v,w), E(T,u,w). Shared zero pins complement wires by E(x,xbar,0); constants and copied wires can be expressed with complements and fresh variables so individual triples have distinct arguments even for repeated circuit inputs or pins. For z=x AND y, take fresh a,b,c and impose
```
E(z,xbar,a), E(z,ybar,b), E(a,b,c).
```
Then a=x-z, b=y-z; these are nonnegative and a+b≤1. Exactly one z remains, and every slack is forced. Explicitly the (z,a,b,c) tuples for (x,y)=00,01,10,11 are 0001,0010,0100,1001. NOT and AND suffice to compile a circuit topologically. Enforce output r=1 by equating it to the pinned true bit (two complement constraints, with a fresh intermediate and pinned zero). Unused free inputs, if any, are kept with complement clauses to keep their ports and retain both settings. Thus for each visible assignment x, the number of completions of the seam report 20x is exactly the number of y for which C(x,y)=1. Both models use polynomial size, and the arithmetic heights and weights stay in the same fixed-grid family. Gate audit: exhaustive replay of 64 Boolean tuples (x,y,z,a,b,c) leaves precisely the four tuples above.

## Compare all counts with one exact count

For an instance S with k visible bit ports write f_S(x) for the number of compatible complete settings, or equivalently marked solutions in the compiled family. Define F(S,T) to mean f_S(x)=f_T(x) for every x in {0,1}^k. Then F is **C_=P-complete**, even if k=1 and both instances are promised the same full support. This is the exact counting class in [Fenner–Fortnow–Kurtz](https://www.cse.sc.edu/~fenner/papers/gaps.pdf), not a new separation of classes.

For the upper bound count ordered pairs of valid completions with equal reports. Guess x and two certificates in fixed encodings and verify their exact equilibria. This realizes the two #P counts
```
A = sum_x(f_S(x)^2 + f_T(x)^2),
B = 2 sum_x f_S(x) f_T(x).
```
Then A-B is the squared Euclidean distance, so no mismatches can cancel. The pair count does not enumerate all reports or guess a report twice. For hardness take two polynomial-time witness predicates having counts h1,h2 whose equality is the given C_=P question. Include a selector x and another selector which chooses either one designated witness or the predicate branch. Force all unused input bits to zero on the designated branch. Build S with counts (1,1+h1) and T with (1,1+h2) by allowing predicate witnesses only at x=1. The compiler preserves the counts exactly. This is a many-one reduction with the required full-support promise.

Testing whether every binary report has **exactly one** completion is in C_=P by the same comparison with the constant-one function; no matching hardness assertion for that test is needed or claimed. In particular, testing full support and testing multiplicity are separate operations. A report can belong to both supports while its integer count differs.

These statements concern the existing weighted **marked fixed-grid** model only. They neither give an unmarked square wiring theorem nor imply P=NP. The two-copy observation is a collision count indexed by the same report, not a comparison of aggregate solution counts.
