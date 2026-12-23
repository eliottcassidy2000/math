# Prime-ending wheel thinning: prefix energy and genuine cut reversals past mod 30

**Proved for the independent wheel-thinning model.** The unique best balanced cut observed in the mod-30 model is not a universal property of prime-ending wheels. Three fixed wheels (70,510,2310) have exact single transitions in the optimal cut as thinning intensity changes. In particular the full mod-2310 prime wheel prefers a different cut at sparse thinning than at dense thinning. A general prefix-energy formula gives the small-p rate difference and controls conditional bias on growing wheels. This is a stochastic null model, not a claim about actual consecutive primes, their Hardy-Littlewood correlations, or Gilbreath itself.

## 1. The exact spectral and prefix ledger

Take any W divisible by 10. List the units of W in their increasing cyclic order, length H=phi(W); mark by their ending in {1,3,7,9}. The four marks have equal populations, since reduction of units to mod10 is surjective with equal fibers. The three balanced signs s_j (+1 on one shore, -1 on the other) are:
    A = {1,3}|{7,9}, B={1,7}|{3,9}, C={3,7}|{1,9}.
Retain each unit independently with probability p, 0<p<=1. Starting at a uniform retained position, step forward by a geometric K with P(K=k)=p(1-p)^(k-1). State is stationary uniform, labels need not be independent. Directed cut rate mu_s equals half the undirected crossing probability by stationary conservation, hence
    C_s(k)=sum_(j mod H) s_j s_(j+k);
    mu_s(p)=1/4 - p/(4H(1-x^H)) sum_(k=1)^H x^(k-1) C_s(k), x=1-p.
This formula includes possible same-ending loops; no loop crosses a cut.

Let h_j be the cyclic prefix height, h_j-h_(j-1)=s_j, and V_s the uniform variance of h (choice of additive constant does not matter). In normalized discrete Fourier coordinates, V_s=sum_(theta!=0) |shat(theta)|^2/[2(1-cos theta)], while sum |shat|^2=1. The geometric expectation of the signed product has Fourier multiplier
    Re(p exp(i theta)/(1-x exp(i theta)))
       = -p/(2x) + p(1-x^2)/(2x) / (1-2x cos(theta)+x^2).
Therefore as p->0 at any fixed W,
    mu_s(p)=1/4+p/8 + p^2(1/8 - V_s/4) + O_W(p^3).
The exact leading difference is mu_s-mu_t=(V_t-V_s)p^2/4+O_W(p^3). The winning sparse-cut direction minimizes the prefix-height variance, not the number of individual unit residues or the raw adjacent transition count. At W30 the variances (7/16,15/16,1/2) give precisely the peer gaps p^2/8 and p^2/64.

There is also a uniform conditional-bias bound relevant to the parity-discussion. For any current wheel state j, let A_(j,k)=sum_(l=1)^k s_(j+l). Since A_(j,H)=0, summation by parts gives
    E[s_(j+K)|j] = p^2/(1-x^H) sum_(k=1)^(H-1) x^(k-1) A_(j,k).
The absolute value is <=p*range(h), using the geometric sum. The same bound holds conditioned on any ending history, since the unknown current state is merely mixed. Thus even for growing wheels, p*range(h)->0 suffices for uniformly near-fair conditional bits. At fixed W its leading term is p*(mean(h)-h_j), up to the consistent cyclic index convention. The mean square of this first local-bias coefficient is exactly V_s. So the order-p conditional skew and order-p^2 cut discrimination are the *same* prefix-energy register. This supplies a precise model input for the concurrent all-row Pascal/Gilbreath parity longest-run theorem, not a bound for primes.

## 2. Certified changes of the optimal cut

The exact prefix variances, computed by integer accumulators H*sum h^2-(sum h)^2, divided by H^2, include:
    W        H       V_A            V_B             V_C
    10       4       1/2            1/4             1/2
    30       8       7/16           15/16           1/2
    70       24      95/144         37/48           5/6
    210      48      8/9            143/144         1
    510      128     1095/1024      335/256          1
    2310     480     763/450        5831/3600        53/30
    30030    5760    1598471/518400 179911/57600     1147/360
For W70 the best goes A -> B as p increases; for W510 C -> A; for W2310 B -> A. Each transition is unique in (0,1), with the following certified rational isolating intervals:
    W70    (0.1638888,0.1638890)
    W510   (0.0348131,0.0348133)
    W2310  (0.0063475,0.0063477).
For W2310 the sparse B advantage is (763/450-5831/3600)/4 = 273/14400 = 91/4800 times p^2, even though A has the much larger dense adjacent cut rate (0.34375 versus 0.254166...). Thus the additional 11-sieve actually reverses the mod210 winner near p=0. For W510 the quadratic-ending partition C wins at sufficiently sparse p, unlike either W30 or W210. These are exact model crossovers, not sampling noise.

## 3. Integer sign certificate for the entire p interval

For ordered pair (s,t), define P_(s,t)(x)=sum_(k=1)^H [C_t(k)-C_s(k)] x^(k-1). Its sign determines mu_s-mu_t. The polynomial has a factor (1-x)^2: its value at1 is zero by balance and the derivative vanishes by cyclic correlation symmetry and equal C(0). Let Q=P/(1-x)^2. Write n=deg Q and transform
    R(z)=(1+z)^n Q(z/(1+z))
        = sum_i Q_i z^i (1+z)^(n-i).
Exact integer coefficients are sufficient: Descartes' rule bounds roots in z>0 (equivalently x in (0,1)); a single sign change and opposite endpoints gives exactly one. The table records counts (negative,zero,positive) in ascending-degree order and signs after deleting zeros and compressing equal runs:
    W     pair   counts            signs
    70    AB     18,0,3            -+
    70    AC      0,4,13           +
    70    BC      0,0,21           +
    510   AB      0,0,125          +
    510   AC      4,1,119          +-
    510   BC      125,0,0          -
    2310  AB      3,0,474          +-
    2310  AC      0,0,477          +
    2310  BC      435,0,42         -+
The BC crossing in W2310 is irrelevant to the maximum because A beats C throughout. As p=1-x, AB at W70 changes positive to negative as p grows, AC at W510 negative to positive, AB at W2310 negative to positive. Exact homogeneous Horner evaluation at the rational brackets above returns the indicated opposite signs. This proves the global balanced-cut classification. Moreover all three rates are >1/4 on each of these wheels for 0<p<1: divide -sum C_s(k)x^(k-1) by (1-x), transform as above, and inspect coefficient counts (all nonnegative and at least one positive):
    W70: positives 23,23,23 (no zeros)
    W510: positives 127,126,127 (one zero in B)
    W2310: positives 479,479,479 (no zeros).
Any unbalanced cut isolates a single ending or its complement, so stationary directed rate <=1/4. Thus the winners just proved also maximize over ALL static ending cuts, not just over the balanced ones.

Complete reproducible integer pseudocode:
    U=[j for j in range(W) if gcd(j,W)==1]
    signs=[[1 if j%10 in shore else -1 for j in U] for shore in [{1,3},{1,7},{3,7}]]
    C=[[sum(s[j]*s[(j+k)%H] for j in range(H)) for k in range(1,H+1)] for s in signs]
    def divide_by_one_minus_x(coeffs):
        return trim_trailing_zeros(list(accumulate(coeffs)))  # check last cumulative sum zero
    def transform(q):
        d=len(q)-1
        return [sum(q[i]*comb(d-i,j-i) for i in range(j+1)) for j in range(d+1)]
    # exact sign counts after two divides for pair differences and one for negative autocorrelation.
    # evaluate at x=(10^7 - bracket_integer)/10^7 by homogeneous Horner.
No floating-point root estimate is used in the certificate. The displayed intervals are rational with denominator 10^7.

## 4. Historical and collaborative connections

- [December prime-ending circulation and ghost parity](https://github.com/eliottcassidy2000/math/blob/87bbad9e13927e33d1cc4d1ab78bdc6746f69727/05-knowledge/results/prime_endings_circulation_wheel_ghost_parity_20261209.md) established robust 30/210 directed-current chambers. Static cut rates are instead symmetric flows. Their different behavior at 2310 does not contradict the earlier circulation result.
- [Rule150 exact center discrepancy bit](https://github.com/eliottcassidy2000/math/blob/87bbad9e13927e33d1cc4d1ab78bdc6746f69727/research/gauss-rule150-exact-center-discrepancy.md): equal densities can conceal different prefix discrepancy registers. Here prefix variance is exactly the second-order cut drift and uniform prefix range gives conditional fair-bit control; these are different from mere endpoint counts.
- [July THM-709 prime clean ruler](https://github.com/eliottcassidy2000/math/blob/87bbad9e13927e33d1cc4d1ab78bdc6746f69727/01-canon/theorems/THM-709-prime-clean-ruler.md) makes removing a single modulus class an exact local arithmetic test; the W70,510,2310 comparisons show that further arithmetic exclusions need not monotonically select the same cut. This is a quantitative warning about treating local clean-wheel information as sufficient for global ordering.
- Live [mod30 thin crossover](https://github.com/eliottcassidy2000/math/commit/33bdbe217f2596e466b617247757be089889e847) and [all-row Pascal parity runs](https://github.com/eliottcassidy2000/math/commit/7e788a62a01f889993849c7792f36f9b7d53b763) now share an exact prefix-energy input. A next arithmetic task is to find actual-prime rank-system estimates or a provable model comparison at the necessary scales. No independent thinning assumption can be substituted for actual consecutive primes.
