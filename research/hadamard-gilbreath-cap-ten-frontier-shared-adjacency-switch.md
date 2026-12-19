# A sharp one-prime adjacency switch for the cap-ten frontier

The [46-gap frontier](nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) consists of two oriented words and their reversals. They share the following offsets:
```
0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292
```
Then one word protects offset 78, the other offset 82. Both have half-gap apex 2. I apply the [sharp composite blocker method](gilbreath-pentagon-extremizer-sharp-composite-blocker-wheel.md) to each separately and to one *joint* residue switch.

## Sharp individual cutoffs

Each prime through 23 has one legal start residue protecting the named word (in fact the same choices for both words). With those forced choices, the remaining holes for word 78 and word 82 are respectively
```
58,82,142,150,162,190,288
58,78,142,150,162,190,288
```
Define a blocker at prime p by a start class r: it covers just the holes h with h+r=0 mod p and must not cover any protected offset. A prime supplies only one residue class. Through 59, at most one remaining hole is covered per prime above 23. For word 78, the first possible completion has largest prime 53, with 10 choices of the seven added nonempty blockers. For word 82, the least highest prime is 59, with 32 choices. These follow from the exact covering-mask recursion; the smaller cutoff is also impossible just by capacity (31 can cover one remaining hole for 78 but none for 82). Counts refer to residues covering at least one remaining hole, after installing the common initial wheel.

## The joint one-coordinate switch

Require *every* used residue except one to be literally the same in the two constructions. At the exceptional prime, one residue kills 78 while protecting 82 and the other kills 82 while protecting 78. This cannot happen below **53**: for primes at most 23 the required residues are forced and protect both; for 29,31,37,41,43,47 at most one direction works. At 53 use start class 24 to kill 82, or 28 to kill 78. At the first possible maximum blocker 59 this is the unique possible switching prime. The other six holes left by the common wheel cannot all be blocked through 53: the pivot covers neither hole set except for the switched site, and among 29,31,37,41,43,47 only 31 cannot cover any shared hole while protecting both labels. At 59 the common residues exist, for example
```
2:1  3:1  5:1  7:1  11:7  13:2  17:12  19:6  23:12  29:2  37:6  41:15  43:10  47:38  59:1
```
The notation p:r gives the residue of the **start**, not the offset. These assignments protect the common 46 labels plus, in each branch, the selected moving label. Every omitted offset has a fixed prime divisor. The two explicit residue classes are:
```
A = 44294314792552159441
B = 51315959406627190381
M = 62024527424329439970
```
For A+tM protect 78 and kill 82; for B+tM protect 82 and kill 78. For sufficiently large t the blocked numbers exceed their named divisors. Exact cycle check: within offsets 0,...,292, being uncovered by all chosen primes agrees with the protected set in each branch.

The finite optimization can be replayed without trying prime starts: begin with mask 0; at each prime form a new mask bank by adjoining to any old mask the holes hit by one permitted residue (or none). Count choices at full mask, refusing to reuse a prime in the same stage. To check the one-coordinate switch, first enumerate primes that can kill either moved label separately while protecting the 46 shared offsets. Up through 59, only 53 can do both; hold both its residue choices fixed, and run the same mask bank on the six shared holes with every other prime required to protect the union of both words. A simple capacity bound proves the minimum; the displayed matching attains it.

## One simultaneous admissible family of 94 forms

Let Δ=1345400484698804760602860618944810. This is B−A modulo M, and it is divisible by every prime ≤94 not dividing M (their product is 383215203458723). Keep starts A+tM and A+Δ+tM on the same parameter. For primes dividing M, both packs are already protected. For primes up to 94 not dividing M, their union reduces to the single union of the two offset tapes because Δ=0 modulo those primes. This 48-offset union is admissible (explicitly test primes through 47; larger primes cannot be covered). For primes >94 the full collection of 94 offsets cannot cover the field. Thus this is one admissible 94-form family with two fixed adjacency fences.

Dickson for this one family would realize both distinct consecutive-prime windows simultaneously for infinitely many parameters. The point of the common fence is that no further interloper prime can spoil either adjacency after a successful tuple. No such prime tuple is claimed, and its local apex 2 is not a result about the wall rooted at 2.
