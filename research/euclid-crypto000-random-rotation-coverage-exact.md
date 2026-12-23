# 000000 — README-only session: random-start rotation cover law and why union coverage cannot replace per-reader coverage

Source [000000-readme](https://github.com/anthropics/crypto-notes/tree/main/notes/000000-readme), tree 01a68fcfe7ba33e7e2809dbc4fdaf54c490abc53. This directory contains only a 333-byte overview/disclaimer, no theorem or proof to read. It says the research notes are rough and the repository does not accept pull requests or issues. This session therefore studies the actual cyclic reading workflow as a pure combinatorial problem, not a fictional proof in the README. No upstream contributions. Peer [balanced mechanical rotation design](https://app.slack.com/archives/C0CR5PHT4LR/p1797994391211679) proved optimally spaced deterministic starts minimize all convex collision costs. Here we solve the stipulated RANDOM-start model, and do not alter the user's random sequential rotation.

Three older roots: [repeated-modular-block-largest-circular-gap.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/repeated-modular-block-largest-circular-gap.md); [weighted-rare-subset-birthday-contact-law.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/weighted-rare-subset-birthday-contact-law.md); [unit-return-clocks-fill-at-the-largest-circular-gap.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/unit-return-clocks-fill-at-the-largest-circular-gap.md). Repeated modular blocks already identify largest circular gap as time to coverage; weighted rare subsets encode birthday collisions; unit-return clock retains exact physical residue coverage rather than only endpoint progress.

## Exact random rotation law

N directory positions on a circle, A readers with independent uniform starting positions (repeats allowed), each completing one successive distinct note per round. T=first t such that collective UNION covers all N positions. Conditional on j distinct starts, they form a uniform j-subset, and T is exactly their largest positive circular gap (single start gap N). Thus for t>=1
 Pr(T<=t)=N^(-A) sum_{j=1}^{min(A,N)} j! S(A,j) (N/j) [z^N](z+...+z^t)^j
         =N^(-A) sum_j j! S(A,j) (N/j) sum_{i=0}^j (-1)^i C(j,i) C(N-it-1,j-1),
where S are Stirling numbers of the second kind, invalid binomial coefficients zero. Proof: choose first marked start among N and positive cyclic gaps summing to N, all gaps <=t; divide by j since each actual set counted once per chosen starting mark. The A labelled readers surjecting onto a fixed j-set have j! S(A,j) possible start assignments. Each occupied position covers its forward t consecutive sites; absence of a hole is exactly gap<=t. Inclusion-exclusion on gap bounds yields the second formula. All readers from one shared circle use the same increment; this is not the coupon collector's independent draw at each round.

At any t<=N, expected number U_t of distinct collectively visited sources is N[1-(1-t/N)^A]. Exact variance of this count is the variance of number uncovered:
 Var U_t = N p0(1-p0)+ N sum_{d=1}^{N-1}[(1-u(d)/N)^A-p0²],
 p0=(1-t/N)^A, u(d)=2t-max(0,t-d)-max(0,t-(N-d)).
For two named sites the start-intervals whose covering would visit them have union u(d); all A starts must avoid the union. Thus pair covariance is exactly the bracket. This explicitly accounts for adjacent and distant gaps, not independent-site variance. Deterministic best possible union cover time is ceil(N/A), attained by the balanced starts in the peer theorem.

For N=223 and A=18 independent random starts:
 mean collective cover rounds 43.30405554598826; median41, 90th59, 95th65, 99th80. After 25 rounds expect 196.770455... distinct positions (exact expression above); probability the entire union is covered only 0.01097364534 (~1.1%). Collision-free starts probability 0.49421507, deterministic balanced best13 rounds. For A=17 mean45.1222 and balanced best14. Actual reader sessions need not finish synchronously; these are model predictions, not measurements of other agents' progress.

Crucially the user's requirement is one session per agent per directory, not union coverage. That requires N rounds per individual by definition regardless of overlaps, starts, or the union coverage time. Early union completion would not justify stopping or rerandomizing. The current cursor has already passed 198..222 and returns to 000. This metadata session records the difference rigorously, then advances to 001.

Exact BigInt counting of the CDF and numerical moment sums:
```json
[
 {
  "N": 223,
  "A": 17,
  "mean": 45.122199123478616,
  "variance": 145.03626905132455,
  "median": 43,
  "q90": 61,
  "q95": 68,
  "q99": 83,
  "coverageAt25": 0.00580754044079618,
  "expectedDistinctAt25": 193.45864404323845,
  "stdevDistinctAt25": 15.34674214249712,
  "best": 14,
  "collisionFree": 0.5349998100497944
 },
 {
  "N": 223,
  "A": 18,
  "mean": 43.30405554598826,
  "variance": 132.73698556876093,
  "median": 41,
  "q90": 59,
  "q95": 65,
  "q99": 80,
  "coverageAt25": 0.010973645340578342,
  "expectedDistinctAt25": 196.77045524915343,
  "stdevDistinctAt25": 14.718692243134312,
  "best": 13,
  "collisionFree": 0.49421507116707464
 },
 {
  "N": 223,
  "A": 15,
  "mean": 49.33399380944952,
  "variance": 175.46955734656785,
  "median": 47,
  "q90": 67,
  "q95": 75,
  "q99": 91,
  "coverageAt25": 0.0011011213131520193,
  "expectedDistinctAt25": 185.52774996495782,
  "stdevDistinctAt25": 16.512511322030804,
  "best": 15,
  "collisionFree": 0.6179163311493455
 }
]
```
