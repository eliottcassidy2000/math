# Exact period-four physical lift dimension and the higher dyadic imbalance obstruction (121)

Manifest only: 000121-perfect-encodings-beyond-log-depth, tree c5dd3e29a4240b74d92d27d67bf8210fe08733c1. Independent public combinatorics, not cryptographic analysis. [120](https://github.com/eliottcassidy2000/math/commit/439a01c8f23875aab3897484951da73cb4432d28) gave a simultaneous physical section and sharp ABSTRACT binary length. Here we distinguish actual coordinate names. Count only varied coordinates among a set of representatives realizing all orbit-pair Hamming minima simultaneously. For period-four full topology (t=4,5,6,7) the exact minimum lengths are
 t:          4  5  6  7
 abstract:   8 18 38 78
 physical:   8 18 39 81.
This holds on every quotient component.

## Time-XOR syndrome
Given P=2^r physical representatives x_s of successive orbit points, form z=sum_s x_s in F2. Its syndrome on a linear read q is sum_s q(F^s u) = Delta^(P-1) q(u), since all binomial coefficients of P-1 are odd. Thus it is independent of choice of representatives. If maximum motif index is below P-1 this syndrome is zero; otherwise the canonical J_(P-1) reads have value one and all smaller index motifs have zero. On a full topology (whose maximum index is less than P), the same decoder as 119 annihilates the first P-2 contraction quartets, then charges every surviving final quartet once at its doubled cost. Hence the minimum weight of this time-XOR syndrome, over all lifts, is
 B=0 if t<2(P-1), and B=2^(t-(P-1))-2^(P-2) otherwise.
Moreover the explicit linear section of 120 attains that syndrome minimum, because on the layers before the final contraction it simply duplicates the canonical bit twice and at the charged contraction selects one of the two differing pair parities. The active coordinates of z are exactly the physical bit columns having odd weight over the P phases.

## Period four: exact length
Every nonconstant column of length four is either balanced (weight two) or odd (weight one or three). Its contribution to the total unordered-pair Hamming distances is 4 or 3 respectively. If L is physical varying-coordinate count and b is its odd-column count, total pair distance =4L-b. The same total equals 4L_abs because the optimal abstract Walsh embedding of 120 uses balanced columns. Therefore L=L_abs+b/4. The preceding time-XOR decoder proves b>=B, with equality in the simultaneous isometric physical section. For P=4, B=max(0,2^(t-3)-4), yielding the displayed exact values. For period two any varying bit is automatically balanced, so physical and abstract optima agree.

## General obstruction
For P>=4, any odd column is unbalanced because P/2 is even. Every varying column contributes at most P²/4 to unordered-pair distance, and every odd column loses at least one from this amount. Thus at full-depth rungs t>=2(P-1), any physical minimum-distance simultaneous lift needs at least L_abs+ceil(4B/P²) varying coordinates. Abstract optimum is impossible there despite the exact ultrametric having a balanced abstract Walsh embedding. For P>=8 there are additional possible even-but-unbalanced columns, so this does not settle the whole higher-period physical optimum.

## Independent representative-level test
Choose arbitrary lower binomial coefficients for each canonical lifted quartet read, with highest coefficient 1. These satisfy the marked time identities needed in the proof (not all choices need come from the same original orbit). Construct the recursive section for 100 such synthetic assignments at each t=4,...,7. All pairwise distances and active/odd counts match:
```python
from random import Random
from math import comb
R=Random(121)
def run(k,j=1):
 n=2**k
 if k<2:return [[0]*n for t in range(4)]
 V=run(k-2,j+1);E=[]
 for g in range(n//4):
  c=[R.randrange(2) for _ in range(j)]+[1]
  E.append([sum(c[i]*comb(t,i) for i in range(j+1) if i<=t)%2 for t in range(4)])
 return [sum(([V[t][g],0,V[t][g]^E[g][t],0] for g in range(n//4)),[]) for t in range(4)]
for t in range(4,8):
 for z in range(100):
  A=[[] for _ in range(4)]
  for k in range(2,t+1):
   B=run(k)
   for s in range(4):A[s]+=B[s]
  active=sum(len(set(v))>1 for v in zip(*A));odd=sum(sum(v)%2 for v in zip(*A))
  D=[2**(t-1)-1,2**(t-2)-2]
  for u in range(4):
   for v in range(u):assert sum(x!=y for x,y in zip(A[u],A[v]))==D[(u-v)%2==0]
  assert active==D[0]+D[1]//2+odd//4
  assert odd==max(0,2**(t-3)-4)
```

Roots: [anchor-chain four-phase Smith tower](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchor-chain-smith-mixed-four-phase-tower.md) preserves a hidden phase arithmetic not visible in rational rank; [starting-phase four-sign survey](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/four-phase-wheel-sign-and-global-phase-choice.md) shows why odd lengths obstruct alignment; [four-arc Witt carry adaptive phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/four-arc-witt-carry-adaptive-parity-phase.md) retains a carry bit beyond simple parity. Hardy's diagonal nilpotent census similarly preserves a pointed mod-4 obstruction after global convergence is known. These are exact yet distinct mechanisms; no theorem here about Chan–Pak or the original Rule30 prize.
