# When the 3-to-7 bias turns: a golden threshold, a gap horizon, and a Pisano mark

**PROVED:** the exact gap-truncated current for the independently thinned 30-wheel, including its final-negative horizon; the different sparse order for 210; a general odd-order cancellation rule; exact Pisano half-phase transport and a \(p^2qr\) depth invisibility test. **FINITE-EXACT:** the gap budget up to twenty million. **CONDITIONAL:** the fixed-36 prime current eventually goes negative under the relevant Hardy–Littlewood estimates. None of these proves the eventual all-gap current unconditionally.

Inherit [the four-ending current and wheel chamber](prime_endings_circulation_wheel_ghost_parity_20261209.md), [the independent marked ending atlas](prime_ending_divisor_transport_20261209/FLOW_AND_COMPARISON.md), [the 2,4,6,8 twin stencil](twin_sandwich_2468_tetrahedral_gate_20261209.md), [the 220/820 double-null calculation](aliquot_220_820_double_null_log_zeta_20261209.md), [all-base Pisano readouts](pisano_all_bases_least_return_20261207/README.md), [golden local lifting](strong_tournament_balance_golden_rigidity_20261014.md), and the [short-switch fixed-gap sieve](chanpak_prime_parity_inverse_20261122/FIXED-GAP-SIEVE.md). Use \(J_{37}\) for oriented \(3\to7\) minus \(7\to3\) comparisons. For a truncated physical gap list this is just one current entry: the six truncated entries need not be a conserved flow. The full closed word is the object whose currents live in the earlier tournament chamber.

## 1. The short band really runs backward

For a periodic wheel of physical width \(Q\), accept its candidate positions independently with probability \(\theta\), and write \(t=1-\theta\). A potential transition contributes \(\theta^2 t^j\) iff there are \(j\) eligible interior candidates, all of which are omitted. Keep the physical gap and \(j\) as separate coordinates. For \(Q=30\), scanning the period \(1,7,11,13,17,19,23,29\) gives the six nonzero first-period polynomials for this entry:
\[
\begin{array}{c|rrrrrr}
\text{gap}&4&6&14&16&24&26\\ \hline
 [J_{37}]/\theta^2 &1&-2t&t^2&-t^4&2t^5&-t^6 .
\end{array}
\]
Each extra period multiplies its term by \(t^8\) and adds 30 to its gap. On the 210-wheel the gap-4 entry is \(5\), and gap 6 is \(-(2+8t)\) in the same units. Thus the two-short-gap score is **\(2\theta-1\)** on 30 and **\(8\theta-5\)** on 210: it runs opposite to the full current at sparse retention. The bank \(\{2,4,8\}\) sees only gap 4 of this particular pair: \(3\to7\) needs \(h\equiv4\bmod10\), and \(7\to3\) needs \(h\equiv6\bmod10\). It excludes the strongest short control, never mind the longer recovery.

On 30 the first nontrivial cumulative repair at 14 is exactly \((1-t)^2\). At **16** this becomes
\[
 (1-t)^2-t^4=(1-t-t^2)(1-t+t^2).
\]
So the second dip switches sign at the **golden retention \(\theta=\phi^{-2}\)**. This is the Fibonacci characteristic polynomial in reciprocal coordinates: \(1-t-t^2=\det(I-tM)\) for \(M=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\). Its reciprocal generates the integer Fibonacci recurrence. It arises from the actual interior-site count at gap 16, not from identifying the 30-wheel with a Fibonacci orbit. The cumulative prefix at 24 is positive for \(0\le t<1\), since it is \((1-t)^2+t^4(2t-1)\); for \(t\le1/2\) the first term dominates. At 26 the prefix is \((1-t)^2(1-t^4)>0\). Summing all periods gives the exact full entry
\[
                       J_{37}^{(30)}(\theta)
                       =\frac{\theta^4}{1+(1-\theta)^4}.
\]
For \(0<\theta<1\) this lies in the previously proved strict chamber together with the other entries, but at \(\theta=1\) the 30-wheel still has diagonal ties. The 210-wheel is strict even at \(\theta=1\).

### Last negative cutoff in the model

Only the within-period cutoffs \(r=6,16\) can be negative. Denote their first-period cumulative polynomials by \(B_6=1-2t,\ B_{16}=(1-t)^2-t^4\), and set \(A=(1-t)^2/(1+t^4)>0\). The cumulative value in units \(\theta^2\) at \(30k+r\) is
\[
             A(1-t^{8k})+t^{8k} B_r .
\]
If \(B_r<0\), this value is negative exactly when
\[
    k<\frac{\log(1-B_r/A)}{-8\log t}.
\]
Thus this gives the exact last negative gap cutoff with the strict-inequality rounding (largest integer \(k\) is ceiling minus one); none exists at \(\theta\ge1/2\). In the sparse limit both eligible numerators tend to \(-1\), so the final negative physical cutoff is asymptotic to
\[
                    \frac{15}{2}\,\frac{\log(1/\theta)}{\theta}.
\]
A finite band of positive cumulative sums therefore does not bound the eventual sign horizon uniformly in retention. This is a precise version of why looking farther along the wheel can be forced.

## 2. What adding 7 changes besides the sign

For an arbitrary word of \(m\) candidates per period write \(J^{(k)}_{ab}\) for its stride-\(k\) current, and \(P(t)=\sum_{k=1}^{m-1}J^{(k)}_{ab}t^{k-1}\). Stride reversal gives \(P(t)=-t^{m-2}P(1/t)\). Hence a nonzero numerator has **odd order of vanishing** at \(t=1\) (substitute \(t=e^s\) and remove the central exponential to obtain an odd function). In the full geometric sum \(\theta^2P(t)/(1-t^m)\) this allows sparse orders \(\theta^2,\theta^4,\theta^6,\ldots\), not an arbitrary order.

The first possible coefficient has a short graph ledger:
\[
 -P'(1)=\sum_{i:\,\text{label }a}\sum_{j:\,\text{label }b}
                   \left(m-2(j-i\bmod m)\right),
\]
using the forward candidate distance in \(1,\ldots,m-1\). Each pair contributes its forward stride and its complementary reverse stride. Marginal frequencies alone cannot read this ledger. On 30 it vanishes and the first nonzero sparse order is four; on 210 it is exactly 48, for \(m=48\), and \(J_{37}^{(210)}\sim\theta^2\). The earlier Bernstein calculation gives positive sign at all rates, and the short forward-distance sum explains the change of sparse order independently of it.

If one calibrates the model to prime density, \(\theta\sim Q/(\varphi(Q)\log X)\). The two equally sign-correct models then predict different orders:
\[
 J_{37}^{(30)}(X)\sim \frac{3375}{1024}\frac{X}{\log^4X},
 \qquad
 J_{37}^{(210)}(X)\sim\frac{35}{384}\frac{X}{\log^2X}.
\]
These are model constants, not constants for primes. Only the second order matches the scale of the conjectural skew secondary term of [Lemke Oliver–Soundararajan](https://arxiv.org/abs/1603.03720), where both the leading and log-log symmetric terms cancel. This supplies a reason to keep the seventh-prime layer even though 30 already gets the orientation right.

## 3. Actual primes: a fixed-gap prediction that contradicts naive extrapolation

No closing jump is included in the physical-gap budget; the total \(J_{37}\) differs by at most one if one closes the word for the separate circulation observation. At \(X=20{,}000{,}000\) the running currents at \(4,6,14,16,24,26,34,36\) are
\[
 35652,\ -20642,\ 5657,\ -7749,\ 12245,\ 4378,\ 9126,\ 2592 .
\]
The final current is 5040. In each of the sampled cutoffs \(10^6,2\cdot10^6,5\cdot10^6,10^7,2\cdot10^7\), the last negative cutoff is 16 and all running values from 24 onwards are positive. This is finite data.

Under the usual Hardy–Littlewood prime-pair estimates in the prescribed decimal class, plus the fixed-triple upper bound \(O(X/\log^3 X)\) for possible interior primes, the leading fixed-gap weights, up to a common positive constant, are
\[
 \pm\prod_{\substack{p\ge3,\ p\ne5\\p\mid h}}\frac{p-1}{p-2}.
\]
For fixed \(h\), making the pair consecutive changes only a lower-order term: there are finitely many potential third positions. The factor at 5 is common after fixing the allowed ending, while the factor at 3 is two for \(6,24,36\). Thus the conditional leading coefficients of the *cumulative* currents through 6,16,26,36 respectively are
\[
                 -1,\quad -4/5,\quad 6/55,\quad -136/165 .
\]
In particular the positive 36-cutoff cannot persist in this regime: **it should eventually become negative**, even if the all-gap current is eventually positive under the separate conjectural consecutive-prime asymptotic. The two limits (fixed gap horizon and the full current) are not interchangeable. This yields a narrowly falsifiable prediction, not a monotonicity claim or a proof of any infinite prime-pair pattern.

## 4. What the Pisano lift does and does not preserve

Let \(\pi(Q)=\operatorname{ord}_{Q}(M)\), as in the [all-base Pisano archive](pisano_all_bases_least_return_20261207/README.md). Jointly observing the wheel position \(n\bmod Q\) and \(M^n\bmod Q\) gives return time \(\operatorname{lcm}(Q,\pi(Q))\). Over one *fixed wheel site* the marked comparison is a cycle of length \(\pi(Q)/(Q,\pi(Q))\), generated by \(M^Q\). No equality with the number of surviving sites per wheel is assumed.

| \(Q\) | \(\pi(Q)\) | sheets over one wheel site | nontrivial block of \(M^{\pi(Q)/2}\) |
|---:|---:|---:|---|
| 10 | 60 | 6 | \(-I\) at 5 |
| 30 | 120 | 4 | \(-I\) at 3 |
| 210 | 240 | 8 | \(-I\) at 7 |

The listed half-return is identity on the other CRT blocks. Indeed only the local periods with maximal 2-valuation can contribute at the global half-time; the rest divide it. The checks are \(M^{10}=-I\bmod5\), \(M^4=-I\bmod3\), \(M^8=-I\bmod7\) and the exact local orders 20,8,16. Therefore the two wheel refinements each **move the signed mismatch to the new prime**, even while the visible four ending labels are unchanged. This is a finite marked comparison that explains what the smaller clock misses. The identity \(1-t-t^2=\det(I-tM)\) above is an actual Fibonacci link; the four sheets and the recurrence order of the probability denominator are not by themselves a proof that Pisano phase causes the prime bias.

For the \(p^2qr\) rail, the shape \(F=10,U=3,S=7\), \(F=U+S\), and the double-null log-zeta row are unchanged between \(220=2^2\cdot5\cdot11\) and \(820=2^2\cdot5\cdot41\). But the Pisano period changes **60 to 120**: \(\pi(4)=6,\pi(5)=20,\pi(11)=10,\pi(41)=40\). At the common **decimal** period 60 the first returns and the second is \(-I\) on the 41-block alone. At their respective half-periods the active sign thus switches from 5 to 41. This is the same marked-prime substitution at which the earlier signed divisor measure distinguishes 11 from 41, but it is a different readout (local Fibonacci order versus mod-4 character).

One can change repeated depth without seeing it in the period at all. Replace 30 by \(60=2^2\cdot3\cdot5\), \(90=2\cdot3^2\cdot5\), or \(150=2\cdot3\cdot5^2\): all have the \(p^2qr\) shape, but their periods are respectively \(120,120,600\). The extra local factors at 2 and 3 were already supplied by another clock in the lcm. The 5-depth is exposed. This is a sharper version of the earlier principle: support and a return time cannot in general recover how much modification occurred. Keep the local prime-power mark if using the clock as a comparison object.

Finally the older weighted log-zeta row \(t(1-t)^2(1-3t)\) and the wheel numerator \((1-t)^2(1-t^4)\) both have the same second-difference factor and different residuals. One crosses at \(t=1/3\); the other stays positive on the open unit interval. The common vanishing order does not identify their signs. Nor do uniform marked marginals force a current without independence: one can place the symbols of any balanced cyclic word in successive full joint periods, rotating through the available sites for each label, thus realizing opposite currents with the same single-site occupation fractions. The missing input for primes is joint control of successive retained sites, not another scalar period.

## Next test

Estimate the signed gap contributions in a *growing* window, retaining the mod-3 residue and interior survivor count together. A successful argument must survive both hostile controls: the mod-30 model's diverging last-negative horizon, and the conditional reversal at fixed cutoff 36. Compare the [actual +2-path switch sieve](chanpak_prime_parity_inverse_20261122/FIXED-GAP-SIEVE.md): there, preservation of a marked transition under sifting required an explicit mixing estimate, not just matching the clock. This gives a concrete arithmetic analogue of what the current proof still needs.

## Replay (each snippet is a JavaScript function body)

Wheel transition polynomials and moments:
```js
const wheel=(function(){const xs=(function(Q,ps){let a=[];for(let n=1;n<Q;n+=2)if(ps.every(p=>n%p))a.push(n);return a});
function profile(Q,ps){let a=xs(Q,ps),m=a.length,p={};for(let i=0;i<m;i++)if([3,7].includes(a[i]%10))for(let j=1;j<=m;j++){let b=a[(i+j)%m]+(i+j>=m?Q:0);if(a[i]%10+b%10!==10)continue;const g=b-a[i],sg=a[i]%10===3?1:-1;let list=p[g]??=[];list.push([j-1,sg,a[i]]);}return {a,p};}
return [profile(10,[5]),profile(30,[3,5]),profile(210,[3,5,7])];})();
for(let i=0;i<wheel.length;i++){
 const {p}=wheel[i];let moment=0,constant=0;
 for(const row of Object.values(p))for(const [e,s] of row){moment-=e*s;constant+=s;}
 if(constant!==0 || moment!==[2,0,48][i]) throw Error("stride moment");
}
return wheel.map(({a,p})=>[a.length,Object.entries(p).slice(0,8)]);
```

Actual fixed-gap counters:
```js
const N=20000000,s=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!s[p])for(let j=p*p;j<=N;j+=p)s[j]=1;
let T=new Map(),last=7,rows=[];for(let p=9;p<=N;p+=2){if(!s[p]){let a=last%10,b=p%10;if((a===3&&b===7)||(a===7&&b===3)){let g=p-last,r=T.get(g)||[0,0];r[a===3?0:1]++;T.set(g,r);}last=p;}if([999999,1999999,4999999,9999999,19999999].includes(p)){let P=[...T].sort((a,b)=>a[0]-b[0]);let S=0,R=P.map(([d,[a,b]])=>[d,a,b,S+=a-b]);let u=R.filter(x=>x[3]<0).at(-1),q=R.find(x=>x[3]>0);rows.push({N:p+1,total:S,firstPositive:q,lastNegative:u,first:R.slice(0,20),maxGap:R.at(-1)[0]});}}
return rows;
```

Exact Pisano sheet lengths:
```js
function step(m){let a=0,b=1,t=0;do{[a,b]=[b,(a+b)%m];t++;}while(a!==0||b!==1);return t;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let ms=[2,3,4,5,7,9,10,11,20,25,30,41,49,60,70,90,105,150,210,220,420,630,820,1050,1470];return ms.map(m=>[m,step(m),step(m)/gcd(step(m),m)]);
```
