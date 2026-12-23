# Golden critical density for random Rule30 prefix topology (109)
Manifest only: 000109-quantum-feistel-ideal-cipher, tree 1358576eb19c0de57fc223c66f26d0389072112a. Independent public probability/combinatorics. Not a cryptographic analysis and not stationary-center Rule30.

Let final-depth-t leaves be independently retained with probability p>0. Our exact motif theorem [107](https://github.com/eliottcassidy2000/math/commit/b6970cf097f2b175ea9f7bb3b4bc1e5393f5165d) gives component period in terms of maximum motif index mu. Define the integer depth deficit D=t-2mu, of the same parity as t.

## A literal golden threshold
A k-generation pair-lift rooted on an independent leaf bank succeeds with probability f^k(p), f(x)=1-(1-x²)²=2x²-x⁴: either of two child options must have both grandchildren succeed, and the four descendant events are independent. A quartet motif J_j rooted at depth s, with final slack d-s where d=t-2j, has probability
 [f^(j-1)(p_s)]^4, p_s=1-(1-p)^(2^(d-s)).
This counts existence, not expected number of motif realizations; the distinction matters because they overlap.

The fixed points of f in [0,1] are 0, tau=(sqrt5-1)/2, 1. Since f(x)-x=-x(x-1)(x²+x-1), iterates converge to 0 below tau and 1 above, and equal tau at criticality. For fixed d>=0 of the correct parity, all possible roots of a J_j lie at s<=d, with 2^s roots at depth s. Thus sandwich its union probability between the root probability and that probability plus sum of probabilities at all s>=1. Let j→infinity. The critical microscopic retention is
 p_d=1-(1-tau)^(1/2^d).
At p<p_d every term vanishes; p>p_d the root succeeds w.h.p.; p=p_d the root succeeds with tau^4 while every positive-depth term vanishes. Therefore
 lim P(D<=d)=0, tau^4, 1 according as p<p_d, p=p_d, p>p_d.
For any fixed p>0, and fixed parity of t, D concentrates on the smallest allowed d with p>p_d, except at a critical value where it has two adjacent parity-compatible outcomes (d,d+2) with probabilities tau^4 and 1-tau^4. In particular even very sparse constant retention has maximum motif depth only O(1) below the full tree, while the worst-case deterministic capacities in [108](https://github.com/eliottcassidy2000/math/commit/4ab9638ffca1dd3d5cbba4c147b39201b3ac0465) have vanishing density. The fixed-period cap and random maximal period are different questions.

## Exact critical window
lambda=f'(tau)=4tau²=6-2sqrt5. For bounded u define
 R(u)=lim_(n→infinity) f^n(tau+u lambda^-n).
The limit exists uniformly on compact sets: take f^n of f(tau+u lambda^(-n-1)) versus tau+u lambda^-n. Their starting difference is O(u² lambda^(-2n)); f is Lipschitz with K=8/(3sqrt3)<lambda². The successive differences are bounded by O(u² (K/lambda²)^n), a summable series. The limit has R(0)=tau, R(u)=tau+u+O(u²) near zero, and R(lambda u)=f(R(u)). Monotonicity and the functional equation give limits 0 and 1 at the two infinities; for finite real u, shrink u by repeated factors lambda and apply f to see R(u) lies strictly between zero and one. For p depending on j so that 1-(1-p)^(2^d)=tau+u lambda^(-(j-1)), the root probability converges to R(u)^4, and all other roots vanish by strict subcriticality as before. The window width is lambda^(-j), not a central-limit scale.

## Checks
An independent weighted version of the three-register mask dynamic program matches the full-depth root formula for t<=8 at p=0.1,0.5,tau,0.8. The exact weighted recursion multiplies child probabilities because they use disjoint leaves; all probabilities sum to one. Replay:
```python
from collections import defaultdict
def join(a,b):
 l,x,m=a;r,y,n=b
 return (-1 if max(l,r)<0 else max(0,1+max(x,y)), min(l,r), max(0,m,n,1+min(x,y)))
for p in [.1,.5,(5**.5-1)/2,.8]:
 D={(-1,-1,0):1-p,(0,-1,0):p}
 for t in range(1,9):
  C=defaultdict(float)
  for a,u in D.items():
   for b,v in D.items(): C[join(a,b)]+=u*v
  D=C
  assert abs(sum(D.values())-1)<1e-12
  if t%2==0:
   j=t//2;x=p
   for _ in range(j-1): x=2*x*x-x**4
   assert abs(sum(v for s,v in D.items() if s[2]>=j)-x**4)<1e-12
```
## Crosslinks
Shannon's peer component Walsh leakage transition uses p~N^(-1/4) and fixed local quartet observability; the present transition fixes p and seeks nearly full-depth motifs. Both rely on the same named quartets but differ in scale and observable. [Entropy lattice phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md): retain parity of the deficit before rounding rather than pool t. [Dyadic carry Gaussian threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-dyadic-carry-budget-gaussian-threshold.md): contrast a finite-state CLT with the unstable scalar iteration threshold. [Constant phase potential on branching tapes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/constant-phase-potential-for-branching-prime-tapes.md): branches can retain a single recurrent mark without being individually identical; here the quotient period register is dictated by one extremal motif. None claims actual primes have independent retention.
