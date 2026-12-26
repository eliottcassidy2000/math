# Exact all-m fresh-rival boundary, deterministic overshoot, and exponentially sparse near-optimal joins

26 December 2026. This sharpens the [marked negative cost atlas](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479) and answers the physical overshoot question following [the iid coefficient clock](https://github.com/eliottcassidy2000/each-problem/commit/df010b873d7867e279f7183f9eaa9182544c529c). A literal fresh join has a rigid limiting overshoot, not an independent geometric excess. The minimal large-m depth calculation strengthens to **every positive integer m at sufficiently large k**, via the published two-log bound. In addition the optimal joining residue bank is exponentially sparse; even allowing a small linear extra depth does not make the join common.

## 1. Notation and the exact boundary

Fix a known negative cycle mark v, odd period r and total halving exponent E0, with 3^r>2^E0. Its k-repeat positive rail has x=2^(E0 k)m-v, y=3^(rk)m-v. Put R=rk, E=E0 k. A rival is a smaller positive odd seed reaching the same y with a different last odd predecessor than the rail. Inverting the first t<=R odd operations from y also gives an integral fresh negative branch from mark v, because the difference in initial values is 3^R m. Different final positive odd predecessor means a different first inverse exponent, so the negative branch leaves the cycle immediately.

Let S=S_R be the least total halving exponent on a fresh negative inverse branch of odd depth R, with terminal negative magnitude u. The uniform actual inverse policy bounds S=O_v(R) (for example, [depth16 policy](https://github.com/eliottcassidy2000/math/commit/9ee7bd83f4b42ba92c96a292bc96c1a871baae91)). The negative uniform reciprocal/product bound gives
    2^s=(u/v)3^R P_fresh,   P_fresh>=c_v>0,
and therefore S-E grows at least linearly in k, since u>=1 and 3^r>2^E0. Define for large k
    h_* = floor((S-E) ln2/ln(3/2))+1,
    rho = 2^(S-E)(2/3)^h_*.
By multiplicative independence of 2,3, 2/3<rho<1. These definitions use the exact globally minimal cost, not a local policy estimate.

**Theorem.** For all sufficiently large k depending only on v and the fixed cycle, every positive integer m satisfies:

1. No fresh smaller rival can reach y in fewer than R+h_* odd operations.
2. At exactly R+h_* odd operations any such rival MUST use cost S during its first R inverse steps and exponent 1 for each of its final h_* inverse steps.
3. A rival at that depth exists iff
       m == 2^(-S)(u-1) (mod 3^h_*)
   for at least one terminal magnitude u of a cost-S fresh negative branch at depth R.
4. Every such rival Z satisfies
       Z=(2/3)^h_* (2^S m-u+1)-1,
       |Z/x-rho|=O_v(2^-R+2^-E),
   uniformly in m>=1 and the selected minimum-cost word. Consequently its normalized log overshoot satisfies
       -ln(Z/x)/ln(3/2) = h_*-(S-E)ln2/ln(3/2) + O_v(2^-R+2^-E).
   The main term lies strictly between 0 and 1. No geometric or iid overshoot correction is invoked.

The all-m classification at the optimal depth does not ensure a rival for each m. If its congruence fails, no rival at this depth exists. Longer rivals remain a separate question.

## 2. Uniform integer correction versus linear-form gap

For the first R inverse steps of a hypothetical longer rival, with total exponent s>=S, its actual positive endpoint is X=2^s m-u. Each fresh negative inverse step satisfies z_i=2^e_i z_(i-1)/(3-1/z_i), hence u<=2^(s-R)v because every denominator is >=2. Thus X>=2^s(m-v/2^R).

Now take a further h>=0 positive inverse odd steps, with exponent sum T>=h and partial sums T_j>=j. Their exact affine formula is
    Z=(2^T/3^h)(X - sum_(j=1)^h 3^(j-1)/2^T_j).
The last sum is at most (3/2)^h-1, term by term. Consequently for h<=h_*+J,
    Z >= (2^(s+T)/3^h)(m-epsilon_J),
    epsilon_J=v/2^R+(3/2)^(J+1)2^-E.
Indeed (3/2)^h_*/2^S < (3/2)2^-E by the strict ceiling definition. This is a single uniform error bound for arbitrary exponents, not just an optimal word. For h<=h_* take J=0.

For h<h_*, the smallest possible leading coefficient relative to 2^E is at least
    B=2^(S-E)(2/3)^(h_*-1)>1.
By the published [Bondareva–Luchin–Salikhov theorem 1](https://doi.org/10.22405/2226-8383-2018-19-1-15-25), safe exponent 4.117, the nonzero linear form
    ln B=(S-E+h_*-1)ln2-(h_*-1)ln3
is bounded below by c_v k^-4.117, since both integer coefficients are O_v(k). Thus B(1-epsilon_0)>1 for all sufficiently large k: an exponentially small physical correction cannot erase even the smallest possible polynomial logarithmic gap. Since m>=1, (m-epsilon_0)>=m(1-epsilon_0), so Z>2^E m>x. This establishes no shorter extra depth uniformly, not merely for large m at each k.

If the rival uses fewer than R odd steps altogether, take t<R in the negative lift. Its endpoint is
    X=2^s 3^(R-t)m-u.
Using 2^s >= c_v (u/v)3^t and u<=2^(s-t)v gives
    X >= (1-v/2^R)c_v (u/v)3^R m.
As u>=1 and 3^R/2^E grows exponentially in k, this exceeds x uniformly in m for sufficiently large k. Thus no earlier total depth was overlooked.

At exactly h=h_*, if either s>S or T>h_*, the leading coefficient relative to 2^E is at least 2rho>4/3. Since epsilon_0 tends to zero, again Z>x uniformly in m. Therefore a successful rival must have s=S,T=h_*, and the latter requires every tail exponent equal one.

Those all-one inverse moves are integral iff 3^h_* divides X+1. This suffices for every earlier tail move by reduction mod the lower powers; all inverse vertices are odd because each numerator is odd. The minimum-cost negative prefix lifts integrally from y for every m, and X is positive for all sufficiently large k and m>=1. The congruence is precisely the displayed lane condition. It also produces Z>0 for sufficiently large k by the uniform lower bound with rho>2/3.

It remains to guarantee strict descent even if rho is very close to one. Apply the same two-log bound to -ln rho>0, with coefficients O_v(k), obtaining 1-rho>=c'_v k^-4.117. The exact difference
    x-Z = (1-rho)2^E m+(2/3)^h_*(u-1)+1-v
is positive uniformly in m>=1 for sufficiently large k. Finally use u<=v 2^(S-R) in the exact Z formula, and x=2^E m-v, to get the displayed exponential ratio error. The logarithm is Lipschitz on a fixed interval containing these ratios because rho>2/3. This proves the theorem.

## 3. Sparse optimal-depth residue bank, even a linearly wider window

For each k let L_k count distinct residues modulo 3^h_* of the terminal magnitudes u from all fresh cost-S words at depth R. Multiplication by 2^-S and subtraction of one preserve distinctness. Thus the natural density of positive parameters m allowing a fresh smaller rival at the minimum depth is exactly L_k/3^h_* for sufficiently large k. Distinct terminal u determine distinct inverse paths (the forward map is deterministic); and since u<=C_v 2^S/3^R, there are at most that many. Hence
    L_k/3^h_* <= C_v * 2^S/(3^R 3^h_*)
                = C_v rho (2^E/3^R) 2^-h_* .
This decays exponentially in k. Thus optimal joins can attain the lower boundary but are exponentially rare as a subset of the parameter integers, without making an orbit distribution assumption.

A stronger result holds in the length-two mark-5 rail. Even fresh rivals within k/12 extra odd operations above h_* occur for an exponentially small density of m. Let J=floor(k/12). For h in [h_*,h_*+J], the uniform error bound has epsilon_J=o(1), since E=3k. Put Q=(s-S)+(T-h) nonnegative. The leading ratio is rho (2/3)^(h-h_*) 2^Q. If epsilon_J<1/4, strict descent requires
    Q <= 1+ceil(J log_2(3/2))=:q_J,
by rho>2/3. The number of fresh prefixes with s<=S+q_J is at most C_v 2^(S+q_J)/3^R by the product bound and injectivity of the terminal magnitude. Each tail word of h positive exponents with sum at most h+q_J is one of binom(h+q_J,q_J) lists. Each full such word determines at most one progression of m modulo 3^h, because its terminal integrality congruence is linear with coefficient a power of two. Therefore union-bounding over h gives an upper natural density

    C_v (J+1) 2^q_J binom(h_*+J+q_J,q_J)
       (2^E/3^R) 2^-h_* .

For the mark-5 rail, the proved depth16 uniform policy and explicit fresh departure imply h_*<=1.983034 k+O(1); the physical product bound implies h_*>= (ln(9/8)/ln(3/2))k-O(1) >= (7/25)k-O(1). Since log_2(3/2)<3/5, q_J<=k/20+O(1), and h_*+J+q_J< (11/5)k for large k. Use binom(n,q)<= (en/q)^q; the logarithm of the bound divided by k is at most
    (ln(242))/20 - ln(9/8) -(7/25)ln2+o(1) <0
using e<11/4, and monotonicity of q ln(en/q). The strict inequality follows exactly from
    9^100 2^28 > 8^100 242^5.
The log-(7/25) lower comparison is similarly an integer power comparison. Therefore the claimed density is O(exp(-c k)) for some c>0. This is not a universal no-rival statement: it measures the parameter bank at fixed k, and does not assume iid or density of positive Collatz trajectories. It shows why the best free-m progression is a strikingly thin witness once the named cost is retained.

## 4. Finite exact lane certificates from the existing ten-million bank

The previous [all-marked atlas](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479), with [clipped reciprocal improvement](https://github.com/eliottcassidy2000/math/commit/8ce8592e62eff88d315964957bd44a05a31f937b), certifies 528 whole-cycle depths at all heights using product >10 p_v/21. To recover *all minimum-cost endpoints*, not just one, use the slightly stronger cutoff
    21 v 2^S <= 10 * 10^7 * 3^R p_v
instead of the same inequality with 2^(S-1). Then every minimum-cost endpoint lies in the scanned bank. Replaying the 5 million odd starting magnitudes, retaining all tied minimum-cost endpoints, proves 479 whole-cycle complete tie banks.

At a specified finite k the uniform all-m conclusions can themselves be verified by integer inequalities rather than the asymptotic log result. With epsilon_0 as in section 2 check that B(1-epsilon_0)>1, 2rho(1-epsilon_0)>1, and (1-rho)2^E>v-1. To exclude earlier total depths t<R, use the preceding product bound, or independently certified smaller-depth costs S_t and the stricter integer comparison
    2^S_t (2^t 3^(R-t)-v) > 2^(E+t)
for each t. These checks give **448 finite whole-cycle values** with a complete exact all-m lane classification. The exact counts:

|mark|all-height cost certified whole-cycle depths|full min-cost endpoint bank|all-m optimal-depth classification|largest lane count in full bank|
|---:|---:|---:|---:|---:|
|1|197|171|168|8|
|5|85|77|75|5|
|7|97|91|89|5|
|17|19|17|17|8|
|25|24|22|21|4|
|37|23|22|20|5|
|55|21|19|17|2|
|41|13|13|10|3|
|61|31|30|16|5|
|91|18|17|15|4|
|total|528|479|448||

For example v=17, k=1 has R=7,E=11,S=15,h_*=7 and unique minimum endpoint u=263. The lane is m=584 mod2187. At m=584:
    x=1196015, y=1277191, X=19136249, Z=1119999.
The first seven inverse exponents are (2,2,5,1,2,1,2); the next seven are all one. Literal positive integer replay gives that exact path. No smaller fresh seed can reach y at shorter depth, for ANY positive integer m in the parameter rail, by the above exact comparisons. At m outside the lane none can meet the optimal 14-odd-operation depth. The ratio Z/x=0.9364422687..., versus leading rho=2048/2187=0.9364426154... . Here the physical overshoot is predictable from the terminal mark and exact arithmetic rounding.

Finite comparison replay (all integers), using the prior atlas's exact p_v fractions and replay of its memoizing negative census. Instead of keeping one endpoint on a cost tie, retain all endpoints with that same globally certified cost. The following tests express the executed finite gates without floating tolerances:
```
cost_cert(v,R,s): 21*v*2^(s-1)*den(p_v) <= 10*M*3^R*num(p_v)
ties_cert(v,R,s): same inequality using 2^s
d=2^max(R,E+1)
a=v*2^(max(R,E+1)-R)+3*2^(max(R,E+1)-E-1)
rho numerator hp=2^(S-E+h_*), denominator hq=3^h_*
B numerator lp=2^(S-E+h_*-1), denominator lq=3^(h_*-1)
short_gate: lp*(d-a)>lq*d
nonminimal_gate: 2*hp*(d-a)>hq*d
success_gate: (hq-hp)*2^E>(v-1)*hq
early_gate: (2^R-v)*10*num(p_v)*3^R > 2^R*21*den(p_v)*v*2^E
if early_gate fails:
    for every 1<=t<R require cost_cert(v,t,S_t)
          and 2^S_t*(2^t*3^(R-t)-v)>2^(E+t)
then if all gates and ties_cert pass:
    exact lanes = { (u-1)*inverse_mod(2^S,3^h_*) mod3^h_*
                   : u in complete tied endpoint bank }
```
The finite witness for v17,k1 was independently expanded through all fourteen actual positive inverse operations. Exact counts are certified by the stated inequalities, not by a separate unrestricted search in positive m.

Archive connections: [the iid overshoot excess law](https://github.com/eliottcassidy2000/each-problem/commit/df010b873d7867e279f7183f9eaa9182544c529c) concerns a different random-clock model; [the marked negative cost atlas](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479) pins the literal endpoints; [the clipped physical shell theorem](https://github.com/eliottcassidy2000/math/commit/8ce8592e62eff88d315964957bd44a05a31f937b) supplies a uniform product bound. The new mechanism is the polynomial two-log gap outrunning an exponential physical error, plus counting actual congruence lanes rather than treating marked costs as a complete random sample. Ordinary Collatz convergence and the unbounded S_R profile remain open.
