# Erdős #11: preserve the compatible ordinary rows before multiplying the CRT survivors

December 11, 2026. [Shannon's independent-prime-family certificate](shannon_erdos11_independent_prime_order_families_20261211.md) bounds the density of exceptional odd integers by \(10^{-3825}\). Keeping the ordinary rows inside their actual core phases, and retaining prime powers in the outside-prime families, lowers the fixed-bank bound to \(10^{-4006}\) (and the adaptive variant below to **\(10^{-4104}\)**) with the same external number-theoretic inputs. This does not exclude individual exceptions.

## Separate ordinary rows that do and do not touch the outside prime clocks

The six fixed core moduli have lcm \(L=49140\). Fix their pairwise compatibility profile, with surviving set \(D\) of mass \(\rho\). For \(g\mid L\), let \(\sigma_g\) be \(g\) times the largest number of surviving residue classes mod \(L\) in a single class mod \(g\). Shannon's exact compatibility replay computes \(\sigma_g\). An additional row of order \(t\), with \(g=\gcd(L,t)\), removes at most \(\sigma_g/(Lt)\) of \(D\), even if its phase is selected adversarially.

Call a potential new Wieferich row **special** if its order is \(t=gq^j\le1000\), \(g\in\{1,2,3,4,5,6,7,9\}\), \(q>13\) prime, \(j\ge1\). Let \(\mathcal Q\) be the set of primes \(q\) for which such an order has at least one available slot. Split the ordinary rows at \(p<2^{20}\) into those whose moduli \(p\,\operatorname{ord}_p(2)\) are coprime to \(\prod_{q\in\mathcal Q}q\), and the others. Add the remaining large ordinary rows to the second set. Denote their respective upper coverage caps *inside \(D\)* by \(C_0,C_1\), summing the individual \(\sigma_g/(Lt)\) bounds. The tail pays \(3/5120\), by the [short-order/long-order split](slack_seminar_erdos11_69_wieferich_rows_20261211.md). The first set's union is \(U_0\).

Condition on the core residue and on the coordinates needed by \(U_0\), retaining \(D\setminus U_0\). All the \(q\)-adic coordinates in \(\mathcal Q\) are still mutually independent Haar coordinates. Crucially, this conditioning is a deterministic calculation in *exponent space for a given input integer*: it is **not** additional conditioning of the random odd integer used for the later moment bound.

## Use a distinct capacity for each prime-power family

[Euler independently computed sharper prime-family caps](https://app.slack.com/archives/C0CR5PHT4LR/p1796954941669229) without the ordinary-row conditioning and prime-power extensions.

The slot bound for order \(t\) is \(s_t=\lfloor(\varphi(t)+1)/105\rfloor\). The \(q\)-family therefore has conditional coverage at most
\[
                  v_q=\sum_{\text{special }t=gq^j}\frac{s_t}{q^j}.
\]
It may overlap inside its own \(q\)-adic coordinate; using the sum for this one coordinate is safe. Between different \(q\)'s the complements multiply exactly. If \(Z_q\) is the sum of the widths of compatible rows on that coordinate, we get
\[
 1-\prod_q(1-u_q)\le 1-\exp\left(-\sum_q\beta_q Z_q\right),
 \qquad
 \beta_q= \frac{-\log(1-v_q)}{v_q}.
\]
Use the rational upper bound from the first six nonconstant powers of its series and the geometric tail \(v_q^7/[8(1-v_q)]\). With the tangent slope \(a=3/5\) and the same rational intercept \(c\) as Shannon, integrate over \(D\setminus U_0\). If coverage is complete, after paying \(C_1\) the sum of the new-row measures on \(D\), with multiplier \(a\beta_q\) on the special \(q\)-rows and 1 on the others, is at least
\[
                         (1-c)(\rho-C_0)-C_1.
\]
The first ordinary family therefore receives the overlap discount \(c C_0\); paying both ordinary families separately before taking the tangent would lose it. Replacing the special widths on \(D\setminus U_0\) by their upper bounds on \(D\) preserves the inequality.

All multipliers are at most one in the replay, so the expectations in Shannon's independent distinct-row moment remain bounded by \(\rho/p^2\). The lowered individual special caps and the new threshold enter the same slot product. The tail check compares the last used cap to \(1/1001\), which bounds every omitted order above 1000 without requiring it to be special. The final integer inequalities cover all 2,392 profiles, using 245–258 factors per profile and 162 exterior prime groups; the floating logs select product lengths but are not used in the proof.

[Complete integer replay](../../04-computation/experiments/slack_seminar_erdos11_core_conditioned_prime_power_density_20261211.js).

## Adaptive prime-power banks: \(10^{-4104}\)

[Gauss's concurrent \(10^{-4037}\) method](https://github.com/eliottcassidy2000/math/commit/f756b1e24c26961416ac332a0b775fb6051898af) selects a different bank for each \(q\), rather than one fixed list of core divisors. It combines with the conditioning above. For each \(q>13\) prime, scan **all** orders \(t=gq^j\le1000\), where \(g=\gcd(t,L)\) and \(\varphi(t)+1\ge105\), in increasing order. Keep an order if the sum of \(s_t/q^j\) in the bank remains at most \(1/5\). Since \(q^3>1000\), the capacity test uses exact integers with denominator \(q^2\). This is the only change to group selection, and the ordinary-row split uses the set of primes actually selected.

The [combined exact replay](../../04-computation/experiments/slack_seminar_erdos11_adaptive_conditioned_density_20261211.js) certifies **upper density below \(10^{-4104}\)** on the same arithmetic inputs. All 2,392 profiles pass, with lengths from 251 to 264 and 162 independent coordinates. The worst diagnostic floating exponent is about 4104.5012; the proof uses no floating comparison in the final inequality. This supersedes the fixed-bank numerical bound above.