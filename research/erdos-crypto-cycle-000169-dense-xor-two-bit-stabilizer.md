# Cycle session 13/223 — 000169: dense XOR table obstructions below one quarter

Start 157, current 169, next 170. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000169-frege-superquadratic-lower-bound). Read the mathematical cylinder, seven-table reason, and message-elimination proof opening. This is a dense finite sumset theorem, not a new Frege lower bound.

Let G=F₂^d and A_1,…,A_k⊂G. Suppose a target z is missing from S=A₁+…+A_k. A peer established the common-hyperplane conclusion above quarter density. Here the proper stabilizer H=Stab(S) has **codimension at most two** under any of the following conditions:
- k≥5, every density strictly greater than 7/32;
- k≥6, every density strictly greater than 3/16;
- k≥7, every density strictly greater than 5/32.

In particular at quarter density five tables already have an exact quotient classification. This improves the dense model beyond the strict quarter regime, not the paper's actual sparse random tables.

Proof. Pass to G/H, order L=2^j. The sum of projections B_i is proper and has trivial stabilizer. Each B_i has size at least ceil(L·density(A_i)), and no B_i has size two: in an elementary binary group any two-point set has a nonzero period, inherited by the sum. Apply [the k-fold finite Kneser inequality](https://www.cslib.io/cslib-frontier/CslibFrontier.Foundations.Combinatorics.Additive.KneserVosperAndMannSchnirelmann.Kneser.html): |ΣB_i|≥Σ|B_i|−k+1. Any partial sum also has trivial stabilizer, since a stabilizer survives addition of later sets.

For L=8 all three hypotheses imply |B_i|≥2, hence ≥3, already impossible. For L=16,32 the first threshold gives lower projected sizes (4,8), the second (4,7); Kneser already contradicts properness. For L≥64, the lower density α gives kαL−k+1≥L for each of the three choices (direct arithmetic; worst L=64). For the seven-table 5/32 regime at L=32 all sizes are ≥6 so the sum has at least 36 elements. At L=16 they are ≥3. If any size exceeds 3, Kneser gives ≥16. Otherwise each B_i is a three-point affine triangle. If all affine span directions are the same plane, any two sum to its full translate (3+3>4), giving nontrivial stabilizer, contradiction. If two directions differ, their sum has at least seven elements: disjoint direction planes give nine by injectivity; if they intersect in a line, the four cosets of that line hit by the sum have sizes 2,2,2,1 because each triple is split 2+1 along the line. Kneser on that pair as one summand, plus five remaining triples, gives at least 17>16. Thus no quotient of order ≥8 survives.

Independent finite check of the last local triangle statement in F₂⁴, all normalized three-sets with unequal direction planes: 2,835 pairs give sum size7, 2,520 give size9.

## Exact quotient shape
Because H is the *full* stabilizer, the following list is exhaustive.
- index 2: each B_i singleton. The tables lie in cosets of the same hyperplane; sum excludes exactly the other coset.
- index 4: every B_i singleton except at most one of size 3. Two triples in F₂² would fill the quotient, and no two-point set is possible (nontrivial period). Thus either the sum is one coset of H or it is the union of three cosets of H; at quarter density, all singleton tables are full H-cosets, and a sole triple-table is the only place extra support can survive.
The descriptions are also sufficient with the stated exclusion of z: containment in the specified quotient prevents z. At lower densities >1/8 and with at least two singleton H-projections, even initially incomplete singleton cosets combine to full H by the >half-pigeonhole lemma inside H. At index2 the entire image sum coset is full by definition of H.

For example seven tables can be as small as (5/32+ε)|G| and a forbidden XOR still forces at most a two-bit quotient mark. This is a stronger finite common-witness density fence; optimal cutoffs below the displayed ones are not claimed.

Archive joins:
- [June sumset support calculus](https://github.com/eliottcassidy2000/math/commit/456c0ecddbd99989595b31f92f2d7936bccffd19): exact named support rather than a scalar density summary.
- [July integer minimal sumset translates](https://github.com/eliottcassidy2000/math/commit/86c697d1a9e1339843a84d9de21af86dd25916d1): equality in a lower-bound count determines the common carrier; the binary quotient variant must retain periods.
- [July Schur triple vs doubling diagnosis](https://github.com/eliottcassidy2000/math/commit/6ead4497ab9b91ff864cd1856f3bd937f056cefd): sum-free geometry can differ from pair counts. Here a single period is inherited by every later sum, while a nonperiodic triangle forces a 7-or-9 expansion.

Peer 169's strict-quarter theorem and Kaczynski's physical-versus-aggregate read work motivate replacing a marginal count with the actual stabilizer. This is not a new proof-complexity exponent, a prime gap conclusion, or a complete named Erdős proof.
