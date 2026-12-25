# Reflected parity extremes: uniform Poisson and near-fair fixed-count law

Builds on the [exact agreement cylinder](https://github.com/eliottcassidy2000/each-problem/commit/f682f072d224422e51b94866671a682e102de545), the [tight restart window](https://github.com/eliottcassidy2000/math/commit/2c6b1b7f7b17012c186071c2da60fa86473a89e9), and the actual pinned [Plasma reflected words chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/reflected_words.tex), including its stationary-line and uniform fixed-block theorems. A sharp long-run law follows without a uniform theorem for increasing block length.

At date i the line is T^iY=C_i+M_i T^iX with M_i=5 or7 mod8. Let D_i=E_i xor F_i, and L_n be longest agreeing run among dates 0,...,n-1. For integer r>=2 let N_(n,r) count runs starting immediately after a disagreement that contain at least r agreeing columns within the observed interval. Do not count an initial agreement run starting at date 0.

**Theorem.** Uniformly in all prescribed initial lines in 5G, and for integer r=r(n) with n 2^(-r) bounded, under fair independent input,
```
d_TV( Law(N_(n,r)), Poisson(n 2^(-r)/2) ) ->0,
Pr(L_n<r) = exp(-n 2^(-r)/2)+o(1).
```
The same holds under independent input bias p=p(n) satisfying |p-1/2|log n->0, and under the uniform law on words containing exactly j ones whenever |j/n-1/2|log n->0. This is the sharp lattice extreme law, not merely a logarithmic window. For example along n2^(-r)->lambda, the limiting probability of no r-run is exp(-lambda/2).

A marked refinement holds when n2^(-r)->lambda: long-run starting times rescaled by n converge to a Poisson process of intensity lambda/2, whose independent marks are the slope class v=v_2(M_i-1) in {1,2} with equal probabilities and the excess length s>=0 with mass 2^(-s-1). Marks at the truncated end can be discarded at negligible cost. All these are *sampled parity-word laws*, including the fixed-count model, not claims of freshness of actual Collatz highway encounters.

## 1. Fixed short statistics determine the rare intensity

Let F_i be the filtration of input bits at dates strictly before i (distinct from the second parity row). The state and D_i are F_i-measurable. For i>=1 set
```
a_i= 2^v_i 1[D_(i-1)=1 and 2^v_i divides C_i],
v_i=v_2(M_i-1) in {1,2}.
```
By the prefix bijection, agreement through r columns is the equation (M_i-1)X=-C_i mod2^r, with exact probability 2^(v_i-r) on compatible lines and zero otherwise. Therefore the conditional probability that i starts an r-run is precisely a_i 2^(-r), for fair input. For r=2 this is the fixed pattern 100 in the disagreement row (starting at i-1). In a block of b dates from any incoming line, the uniform fixed-three-column theorem gives expected count of that pattern b/8+o(b). Thus
```
E sum_(i internal) a_i = b/2+o(b)
```
uniformly, dropping any o(b) boundary positions.

Under independent bias p near fair, the forced prefix has length r-v; its probability lies between (min(p,1-p))^(r-v) and (max(p,1-p))^(r-v). Hence it is 2^(v-r)(1+o(1)) uniformly over prefixes when r|p-1/2|->0. For r=2 the same comparison transfers the fixed-pattern expectation; in fact Plasma's theorem makes the disagreement row's fixed short patterns fair for every interior p. Thus the same weighted intensity holds uniformly as p approaches 1/2.

If n2^(-r)->0 but r can exceed O(log n), first take a smaller threshold r' with n2^(-r')->0 and r'=O(log n), r'<=r. The union bound below at r' proves the zero-intensity result at r. Hence for the nontrivial regime one may take r=O(log n).

## 2. Uniform block success and Poissonization

Partition n dates into b=floor(sqrt(n)) consecutive full blocks (for now independent input). Only count starts with preceding disagreement and the whole r-run internal to the block. Uniformly conditional on the incoming line, the expected long-start count is
```
(b/2+o(b)) 2^(-r).
```
Two such starts must be separated by at least r+1: a second start cannot have a preceding disagreement inside the first run. For two separated positions the first event is measurable by the second position's filtration. The conditional probability of the second is <=(4+o(1))2^(-r), so the probability of a pair is O(2^(-2r)). The probability of multiple long starts in one block is O(b²2^(-2r)). By the first two Bonferroni bounds the probability of at least one is
```
p_b=(1+o(1)) b 2^(-r)/2,
```
uniformly in the incoming state, since b2^(-r)=O(b/n)=o(1).

For each block its success indicator can be coupled to an independent Bernoulli of probability p*=b2^(-r)/2 with conditional mismatch probability at most o(b2^(-r)). One explicit sequential construction samples a coupling for the indicator given the already sampled input history, then samples that block's remaining input conditional on its actual indicator. The ideal Bernoulli conditional probability does not depend on either history, so these ideal variables are independent. The total mismatch probability is o(n2^(-r))=o(1). Multiple-start blocks cost O(nb2^(-2r))=o(1). Thus the count agrees in total variation up to o(1) with a binomial of floor(n/b) trials and parameter p*, which differs from Poisson(n2^(-r)/2) by o(1) (ordinary rare-event binomial limit, or elementary independent Bernoulli-Poisson coupling costing sum p*²).

Boundary-crossing starts are at most O((n/b)r) named positions plus O(b) final positions, each conditional probability <=(4+o(1))2^(-r). Their union costs o(1). The initial run costs <=(4+o(1))2^(-r). This proves both claims, including tightness about log_2 n and the discrete Gumbel survival law.

## 3. Named mark intensities

Plasma's stationary-line theorem gives the unique stationary law in 5G for interior parameters: M uniform on its coset, C Haar-uniform independently, and the line at the next date is uniform conditional on the preceding column. The same compactness/mean-law argument as in its uniform means lemma applies to every continuous finite-residue test of this line and preceding column, uniformly in the initial line and p in compact interior intervals.

Thus the mean occupation of each run-start mark v=1,2, with C divisible by 2^v and preceding D=1, is 2^(-v-2): previous disagreement has probability 1/2, slope class has probability 1/2, intercept compatibility has mass 2^-v. Weighted by 2^v this gives 1/4 for either mark. Conditional on such a start, the probability of exactly r+s agreements followed by a disagreement is the difference of the two nested cylinder probabilities at lengths r+s,r+s+1. For fair input it is 2^(v-r-s-1); for near-fair p it is this times (1+o(1)) for each fixed s. This gives per-date marked mean 2^(-r-s-3) for each v. Apply the same block coupling with a categorical indicator for each finite set of marks and each fixed disjoint time interval. Multiple starts are negligible as before. The independent rare categorical trials converge to independent Poisson counts in disjoint marked rectangles. All marks with s>=K cost O(n2^(-r-K)), so the finite truncations extend to the marked Poisson process, then K->infinity.

## 4. Fixed-count words: conditional blocks, not conditioning a small error

Let p=j/n, where |p-1/2|log n->0. Uniform words of weight j are independent Bernoulli(p) conditioned on their total count, whose probability is >=c/sqrt(n) uniformly in a compact interior interval by Stirling. Directly conditioning a generic o(1) rare-event estimate would be unjustified; instead choose shorter blocks b=floor(n^(1/12)) and discard the last T=ceil(n^(1/3)) dates (including a possible partial block, O(b)). At a prefix with remaining N>=T, the remaining number of ones K satisfies, except on an event of probability o(1) simultaneously over all such prefixes,
```
|K/N-p| <= C sqrt(log n/N).
```
Indeed under independent Bernoulli(p) each fixed suffix total has the elementary binomial Chernoff tail O(n^(-c C²)); union over at most n suffixes and divide by the count-conditioning probability. Choose C large enough. Every typical remaining bias p'=K/N stays in a compact interior interval and satisfies |p'-1/2|log n=o(1), uniformly.

Conditioned on its actual past, the next b (or b+r+1) input bits form an ordered sample without replacement from K ones and N-K zeros. For a particular word of length d<=b+r+1 with w ones its probability divided by the independent Bernoulli(p') probability is
```
[(K)_w/K^w] [(N-K)_(d-w)/(N-K)^(d-w)] / [(N)_d/N^d]
 = 1+O(d²/N)=1+o(1)
```
uniformly on good prefixes, since b²/T->0. The same multiplicative comparison holds for every event in that block, including rare ones. This is why an additive comparison would be insufficient. Apply the uniform independent near-fair estimates conditionally: block success probability (1+o(1))b2^(-r)/2, and the categorical mark estimates likewise. Sequential coupling on the good-prefix event costs o(1); the probability of any bad prefix is o(1). Boundary starts between retained blocks can be counted by conditioning at the earlier block's starting prefix over b+r+1 bits, with total O((n/b)r2^(-r))+o(1).

For the discarded tail use the global independent Bernoulli(p) law: its O(T+b+r) possible starts each have probability <=(4+o(1))2^(-r) by the forced-prefix bound, and conditioning on weight j multiplies this by O(sqrt n). The result is O(n^(1/3+1/2-1))=o(1) when n2^(-r)=O(1). For the initial run, global conditioning gives the same negligible O(sqrt n 2^(-r)). This proves the uniform count and marked limits in the microcanonical parity bank.

## 5. Finite controls and distinctions

Direct enumeration of x in [0,2^n), y=(C+Mx) mod2^n for n=12,16,18, with slopes -1,5,7 and C=-1,0,3 respectively, counted internal r=4 starts and tested the fixed n/2 parity weight. At n=18 the total counts of internal starts for the three lines are 83,328; 85,708; 116,900 out of 262,144 words; on the 48,620 fixed-count words they are 14,502; 15,307; 20,544. These show real finite entrance dependence. They are not evidence of a uniform finite-n Poisson approximation at such short lengths. The proof uses the known uniform fixed-length mean as b->infinity, whose convergence rate need not be explicit.

An exponent/duration scan of a fixed modular entrance is a different experiment: an exact congruence fixes one phase, so over a consecutive duration interval one obtains a clipped linear/geometric staircase, not Poisson independent time trials. Likewise a fixed orbit's successive highway encounters are not known to supply fresh parity bits. The present fixed-count result uses the exact hypergeometric continuation law; it cannot simply be transferred to a selected rare physical survivor.

Archive links: [literal local repair entropy](https://github.com/eliottcassidy2000/math/commit/fa43279118b472844e954c7abf146a2328a61b22), [critical tilted inverse shadow](https://github.com/eliottcassidy2000/math/commit/6e1a1e779ec91dbc86f10e6f5a032163641ee5d3), [mesoscopic coincidence](https://github.com/eliottcassidy2000/math/commit/49e73bc70de12ac5614ae9636cd27becb2acd91d), [two-place exact transport](https://github.com/eliottcassidy2000/math/blob/aa7e54ae74689b2db2ae409190d9c34fd993a7c2/05-knowledge/results/centered_collatz_prime_lines_20261203/README.md). The shared idea is to retain the named start, terminal condition and count fiber before transferring probability bounds.
