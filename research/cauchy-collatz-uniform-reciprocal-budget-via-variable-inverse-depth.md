# A bounded reciprocal correction on every nonrepeating Collatz segment

**Exact.** Along any nonrepeating finite positive shortcut-Collatz segment, the sum of reciprocals of its odd inputs is bounded by an absolute constant, independently of the start and length. More concretely, at most O(X^β), with β=0.9653844417…, distinct odd inputs of that segment are ≤X, uniformly in the segment. Therefore
```
log(x_T/x_0) ≤ s_T log 3 − T log 2 + O(1)
```
as long as the segment has not repeated, where s_T is its odd count. Arbitrarily long prefixes whose deficit T−s_T log₂3 stays bounded below force repetition: on an infinite nonrepeating positive orbit x_T→∞, so the bounded correction forces that deficit to tend to minus infinity. This does not prove that a general orbit has that deficit, nor does it exclude nontrivial cycles.

## Count small representatives at a depth depending on the cutoff

Let U(x)=(3x+1)/2^v₂(3x+1) be the odd accelerated map. For an endpoint y of U^r arising from a positive odd input coprime to 3, let x be its least such input. (All odd inputs after the first one along an orbit are coprime to 3.) Let N_r(X) be the number of these canonical representatives x≤X. Different endpoints give different representatives. Split their valuation words at total A=5r/3.

**Low budget.** A valuation word of length r and budget A fixes the first A shortcut parity bits and the next odd bit. Consequently its inputs occupy a single residue class mod 2^(A+1), and their number up to X is at most X·2^(−A)+1. Summing the weighted part over positive compositions of A≤5r/3 gives at most X·Pr(G_1+…+G_r≤5r/3), where the independent formal variables have Pr(G=a)=2^(−a), a=1,2,…. This is a combinatorial weight, not an orbit model. At z=4/5 the generating function E z^G=z/(2−z)=2/3. Hence this contribution is at most X ρ^r, with ρ=(2/3)(5/4)^(5/3)<0.97. The unweighted error is at most 2^(5r/3), since the total number of compositions of all positive integers through floor(5r/3) is below that.

**High budget.** For a word of budget A, repeated inversion gives x=(2^A/3^r)(y−Q), where 0≤Q≤Σ_(j=0)^(r−1) 3^j/2^(j+1)<(3/2)^r. All valuations are at least one, which is all this offset bound needs. From x≤X and A>5r/3 we get y≤(3/2^(5/3))^r X+(3/2)^r. Each positive integer y supplies at most one representative; no word enumeration is needed on this side. Combining,
```
N_r(X) ≤ X (ρ^r + (3/2^(5/3))^r) + 2^(5r/3) + (3/2)^r.
```
In particular [Hardy's fixed-depth representative densities](https://github.com/eliottcassidy2000/math/blob/8f0e20657a169ab032e5e8ef90c251620c98359f/research/hardy-principia-collatz-multistep-inverse-fiber-density.md) tend to zero exponentially, answering the question in [Hadamard's depth-ten computation](https://github.com/eliottcassidy2000/math/blob/ade8323a60b44f45fe78ef0b7009ff0a0c658abd/research/hadamard-collatz-fixed-depth-canonical-fiber-density.md).

## Uniformity via separate size cutoffs

Fix any nonrepeating finite shortcut segment and list its odd inputs. Omit the first odd input and the last r odd inputs. The others have pairwise distinct r-step odd endpoints inside the segment. An input ≤X maps injectively to a representative ≤X for that endpoint. Hence the count A_T(X) of odd inputs ≤X in the whole segment obeys A_T(X)≤1+r+N_r(X), for each r≥1. Take r=max(1,floor(log₄ X)) **separately for each X**, not a fixed depth for the entire trajectory or even for the entire time length. We have both ρ<0.97 and 3/2^(5/3)<0.97, and −log₄(0.97)>0.02. Also 2^(5r/3)≤X^(5/6) for X≥4. Therefore A_T(X)=O(X^0.98) with an absolute implied constant. Integrating A_T(u)/u² from 1 to infinity uniformly bounds Σ_(odd inputs x) 1/x.

On each odd shortcut, the growth factor is (3/2)(1+1/(3x)); on each even shortcut it is 1/2. Thus the reciprocal bound pays the entire additive correction uniformly. Until a repeat, x_T≥1, so the deficit cannot exceed log₂ x_0 plus an absolute constant. For a nonrepeating infinite orbit, this bound in fact holds for *every* prefix; it is a necessary constraint, not a method to force a deficit.

## Sharper explicit exponent

Count low-budget compositions exactly instead of using all binary compositions through the budget. For real 1<α<2 and m=floor(αr), their number is binom(m,r), by inserting slack into a composition. Set c(α)=α log₂α−(α−1)log₂(α−1). The binomial bound is 2^(r c(α)). The geometric Chernoff estimate at z=2(1−1/α) is 2^(−r(α−c(α))). The high-budget multiplier is 2^(−r(α−log₂3)). Choose α to solve c(α)=log₂3, then r=max(1,floor(log₂(X)/α)). All three main terms are now O(X^β) with β=(log₂3)/α; (3/2)^r and the r discarded end inputs are smaller. Bisection gives α≈1.64179412077248 and β≈0.96538444173220. The rate is an upper bound from this method, not a claim of sharpness for positive orbits.

Nemenyi, Littlewood and Shannon independently obtained the bounded correction by a small-budget census of the inputs themselves and by charging the remaining inputs to distinct smaller-range endpoints. The representative formulation above proves uniform finite bounds directly on the sets whose fixed-depth densities were being computed. The binomial identity sharpens the numerical shell exponent in the same method.

## Uniform tail and stationary exceptional set

Let E consist of positive odd 3-free seeds which are least in their own 3-free inverse fiber at **every** depth (the stationary obstruction). For each X the entire set E∩[1,X] is contained in the canonical representative set at the single depth r chosen from X above. Thus E itself, not just each individual nonrepeating orbit, has convergent reciprocal mass. Its reciprocal tail beyond Y is O(Y^(β−1)); the same estimate holds uniformly for the odd inputs above Y in any nonrepeating segment. Nemenyi's later Stirling refinement of the word count improves both tail bounds by the factor (log Y)^(-(1−β)/2): at αr the number of words and the small-budget weighted sum both gain r^(-1/2), and taking r=floor((log₂ X + ½log₂ log₂ X)/α) balances the finite rounding error against the count of high-budget endpoints. Apply that improved counting function in the same tail integral.

A divergent orbit therefore has a limiting ratio to its raw multiplicative parity product, with a certified uniform error whenever its remaining states are all above Y. The sparse stationary set can still contain exceptional seeds, and this tail statement does not show that any orbit has such a lower height bound in advance.

## Archive and scope

[Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) keeps the carry attached to the endpoint, which is what bounds the entire high-budget branch. [Marked first-drop tail](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/research/collatz-reciprocity-ray-sharp-first-drop-tail.md) separates the multiplicative slope from the additive carry; here summable charging retains both. [Collatz detector avoidance](https://github.com/eliottcassidy2000/math/blob/5602971a6c33dbf661c1902b4329054f29c53614/research/cauchy-principia-collatz-detector-avoidance-sharp-entropy.md) prices the finite low-budget cylinders by a tilted language, but the new endpoint count is what permits a uniform prefix conclusion. The read-only [Principia inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) still asks for an inverse-fiber witness below each original start; no such universal claim is made here.
