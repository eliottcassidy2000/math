# The four-prime alias has either two or three threshold reversals

The [tight-bank crossing theorem](https://github.com/eliottcassidy2000/math/blob/379776c86db9e5f69587931f07e499c73de732e3/research/gilbreath-tight-moment-alias-exact-threshold-crossings.md) counts roots of a derivative. For the [literal eight-prime, two-moment alias](https://github.com/eliottcassidy2000/math/blob/1346c4031392741fd36523c1b06240abc63f8be2/research/gilbreath-clean-prime-two-moment-alias-clearance-reversal.md) one more derivative is present. That extra term costs **exactly one additional threshold reversal precisely when the three/four clearance gate favors bank A**. This holds for any common Poisson–binomial prefix with positive probability of three or more survivors. Ties are skipped in counting reversals.

## Proof and criterion

Let P(z)=sum p_j z^j be the common prefix polynomial, A and B the literal alias banks in the linked note, and w=z−1. The hazard-polynomial difference in the falling-factorial basis has only Newton terms of orders 3,4. From the checked three-site and four-site clearance differences, the **point** probability difference B minus A is a nonzero constant times

```
w^3 [F(z) + λ(z−1) F'(z)],    F=P''' , λ=1/16407 .
```

Indeed the clearance coefficients on entering counts 3 and 4 have opposite signs, with magnitude ratio 4/16407. Evaluating at z=0 on input z^3 and z^4 fixes the two coefficients and the displayed λ. Dividing by 1−z produces the cumulative difference and leaves the factor (z−1)^2.

Set G=F+λ(z−1)F'. For λ>0 and F real-rooted nonpositive, G has all roots real, and at most one strictly positive. For distinct roots ρ_i of F, G(ρ_i)=λ(ρ_i−1)F'(ρ_i) alternates, so there is one root in each consecutive interval and one to the right of the largest root (G has positive leading coefficient after choosing F with positive leading coefficient). Take limits for multiplicities. The rightmost root is below 1 since G(1)=F(1)>0 and it already lies to the right of the other roots; equivalently the root on (ρ_max,1) follows from the alternating sign. It lies strictly above zero iff G(0)<0 when F(0)>0. If F has a root at zero, write F=z^h H with H(0)>0: G/z^(h−1) has negative value at zero and positive at one, giving the extra positive root. For degree zero there is no extra root. A zero root is removed before counting signs.

Descartes is exact for real-rooted polynomials, as in the tight-bank proof. Hence the cumulative difference changes sign **three times** when 4p_4>16407p_3, and **twice** when 4p_4≤16407p_3 and p_3>0. If p_3=p_4=0 but the prefix sometimes leaves at least five sites, there are three reversals; clearance itself ties but the first nonzero threshold has the opposite sign. This last case is why one must examine the first nonzero threshold, not just threshold zero. The argument also works for any one-slot-longer moment alias whose two derivative coefficients have the same sign, with its own positive λ.

## More clean steps can only remove the extra reversal

A clean step of rate q maps F to (1−3q)F+q(1−z)F'. Provided q·deg(P)<1, its leading coefficient stays positive. For distinct negative roots, evaluation at the old roots puts a new root strictly to the left of the first root, and one root in every consecutive interval. Thus each ordered root moves weakly left, by continuity also allowing repeated and zero roots. A zero root's multiplicity decreases by one in each step until gone. When F(0)>0, the gate F'(0)/F(0) is the sum of the reciprocals of distances to its nonpositive roots and is nonincreasing. Therefore along a growing clean prefix the number of strict reversals can go from 3 to 2 but never return.

## Physical cutoffs on the shift-30 chart

* Four entering sites and a single clean prefix prime give 4p_4/p_3=a−4, where a=p−11 is the eligible-class count. The nearest actual choices on the two sides are p=16421 (two reversals) and p=16427 (three).
* Start instead with 39, condition on that marked state, and add the primes p>335 in order. Through 557 there are 35 steps; the minimum possible count is four, so the gate gives three reversals. The 36th step is at 563. Here 4p_4/p_3=14776<16407 and the count drops to two reversals forever. An exact shortcut: an entering count of four at this cutoff means exactly one missed deletion. Comparing each missed step i with the all-hit path, the subsequent ratios telescope, so 4p_4/p_3=sum_i(a_i−(40−i)), with i starting at 1.

```js
const ps=[];
for(let n=2;n<=16427;n++)if(ps.every(p=>n%p))ps.push(n);
const bank=ps.filter(p=>p>335).slice(0,36);
const ratio=bank.reduce((s,p,i)=>s+p-11-(39-i),0);
if(bank[34]!==557||bank[35]!==563||ratio!==14776)throw Error("cutover");
if(String(ps.filter(p=>16420<p&&p<=16427))!=="16421,16427")throw Error("neighbors");
```

Like the [twelve-mark old-span debt](https://github.com/eliottcassidy2000/math/blob/26f78120e538ebfa46d24c9c4e3c3755a4d72f8f/research/gilbreath-shift-thirty-joint-233-forced-last-and-old-span-debt.md), the endpoint decision depends on what survives the prefix; here the relevant read is a derivative ratio rather than two named matching sites. No implication for endpoint primality or Gilbreath.
