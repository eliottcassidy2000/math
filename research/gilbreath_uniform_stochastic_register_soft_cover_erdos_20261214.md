# A uniform stochastic Gilbreath forecast bank with exponent below one

**PROVED for fixed-cut whole-future prediction in the iid cap-two model with fair raw parity.** For every fixed divided-bit bias q in (0,1), a bank of D common future laws suffices to approximate the future of **every** attainable history at **any given cut**, using a history-dependent mixture and TV error ≤ε, with
```text
D = O_q((1+log(1/ε)) ε^(−β(q)))   for some β(q)<1.
```
At q=1/4 we can take β=50/53 ≈ 0.94340. No shared randomness is needed after choosing the finite bank. It can depend on the cut, and this does not construct a history-consistent online filter or approximate HMM for the generated process. Relative to the original exponent-1 upper bound this works for every full-support biased q. The concurrent [stratum-specific second-moment proof](https://github.com/eliottcassidy2000/math/commit/eac81d477a11c4d4fdc141dc0b0a010050239ae6) gives a stronger upper exponent 0.883770 at q=1/4. Here the additional reusable estimate is the uniform likelihood-truncation bound, with explicit separation between the Chernoff tail and codebook variance; the [common-information lower bound](https://github.com/eliottcassidy2000/math/commit/33dd8733cf57bcc8e9de558085e97a7f566cfd4d) of about 0.610 at q=1/4 is not matched.

## 1. The finite noisy-block bank: upgrade average error to maximum error

Write p=min(q,1−q), and first handle BSC(p); the output complement converts back when q>1/2. Realize a uniform X and Y=X XOR Ber(p) by a uniform latent U and two independent crossovers of probability a=(1−√(1−2p))/2 from U to X and Y. Let Z=(X,Y). This pair channel has information C=I(U;Z)=1+h₂(p)−2h₂(a)<1. The strict inequality follows since the XOR of two independent full-support coins has strictly less entropy than the pair. This is the standard no-shared-randomness [channel-synthesis construction of Cuff](https://arxiv.org/abs/1208.4415); the quantitative bound and uniformization needed here are given below.

Fix C<w<R<1. Draw M=ceil(2^(Rj)) uniform latent words of length j and mix their product pair laws. Denote the resulting joint law by Q. Let P be the desired iid joint law. In each codeword's likelihood ratio against P retain only values ≤2^(wj). The expected TV of Q from P is at most
```text
Pr[ Σ_i log₂(P(Z_i|U_i)/P(Z_i)) > wj ] + (1/2) 2^((w−R)j/2).
```
Indeed the mean mass removed is the displayed probability; the centered truncated mixture has pointwise variance at most 2^(wj)/M because the truncated likelihood's mean is at most 1, so integrate its standard deviation against P. The omitted mean and the expected omitted random mass together cost at most the removed probability in TV. The tail is exponentially small by Chernoff, since the one-letter log likelihood is bounded with mean C<w. Thus for some γ>0 there exists a joint mixture Q with TV at most A·2^(−γj). More explicitly any γ not exceeding both the Chernoff exponent and (R−w)/2 works.

Under uniform X, the average conditional error between Q(Y|X=x) and the exact channel row is at most twice the joint TV: first replace Q_X by P_X without changing its rows, at cost TV(Q_X,P_X) bounded by joint TV. Every row of Q is a mixture of the M output laws P(Y|U=u); the mixture weights are the posterior on the codeword. Thus at least half of the input words have row error at most 4A·2^(−γj).

Translate the bank simultaneously in input and output by a shift in F₂^j. BSC translation invariance carries the good set to its translate. With j+1 independent uniform shifts, the chance a fixed word misses all good sets is at most 2^(−j−1), so the union bound over all 2^j words is ≤1/2. Fix one successful list. The union of the j+1 translated output banks has at most (j+1)M common laws, and each input chooses one good bank and its posterior mixture. The shifts are fixed, not a fresh common random seed. This gives uniform error at most 4A·2^(−γj).

## 2. Spend the codebooks where the odd marker is rare

For a live history, the next first odd raw site J has Pr(J=j)=2^(−j−1), independent of history, and is exactly the position of the first reported 1. By the [Pascal chart](https://github.com/eliottcassidy2000/abstract-structures/commit/01da9569bc2ddcec76eaeac928ad1c2f797cf8), the j preceding zero/two reads, after inversion, are a deterministic old-history offset XOR j fresh independent biased bits. This holds for every j, even if j exceeds the size of the cut: the coefficient of the new j bits in those j reads is unitriangular, and the old-bit contribution is a known vector. Undo the common inverse Pascal chart to get the actual output, place a 1 at J, then append the common iid fair binary tail. Already-odd histories use just one separate law. For q=1/2 an exact two-law bank also follows directly.

Use L=ceil(log₂(2/ε)). The mass of J≥L is at most ε/2 and can use one dummy law. For j<T use the 2^j exact channel rows. For T≤j<L use the uniformized soft cover. The mixture weight of each marker stratum is the true 2^(−j−1). The total extra error is bounded by
```text
sum_(j>=T) 2^(−j−1) · 4A·2^(−γj) = O(2^(−(1+γ)T)).
```
Choose T=ceil(log₂(K/ε)/(1+γ)) for a fixed large K; take min(T,L) if needed. The number of common laws is O(2^T+L·2^(RL)), yielding β=max(R,1/(1+γ))<1. This separates the all-even conditional simulation problem from the rare-gate budgeting problem. Applying a single block code uniformly out to L without stratification would unnecessarily charge its error at full weight.

### Explicit constants at q=1/4

Take w=4/5, R=47/50 and γ=3/50. For one pair draw define I=log₂(P(Z|U)/P(Z)). Given U, the probabilities of both correct, both wrong, and exactly one wrong are A₀=(1−a)², B₀=a² and 1/4. The marginal probabilities of the corresponding pair words are 3/8, 3/8 and 1/8 per unequal word. Since each unequal word also has conditional mass 1/8, E[2^I]=(A₀²+B₀²)/(3/8)+1/4=5/3. The θ=1 Chernoff exponent at w is >3/50, exactly certified by 5^50<2^37·3^50. The variance exponent is (R−w)/2=7/100. Thus β=max(47/50,50/53)=50/53.

## Scope and comparison

This answers the upper-bound question for all fixed full-support q with a separate construction from the [random-copy-mark bank](https://github.com/eliottcassidy2000/math/commit/80db04e08a3f5bc036109584bf121e0443ac5eab). The latter can be much sharper near fair bias. The exact per-block rate can approach C, but the whole weighted problem trades code size against exponential accuracy; it would be incorrect to assert a whole-future exponent C from this argument. The gate weights and channel are iid inputs, not assumptions justified for prime cones.
