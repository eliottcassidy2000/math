# Exact adaptive orientation budget for stationary Rule210, all read counts

22 December 2026. Extends [Parmenides's optimal four-read orientation](https://github.com/eliottcassidy2000/math/blob/c17313fff79584d5ed1775f71dc42334a93ad15c/research/rule210-stationary-adjacent-walsh-and-adaptive-orientation.md) and [Riemann's all-budget fixed-bank rank schedule](https://app.slack.com/archives/C0CR5PHT4LR/p1797946996144099). This is the fair stationary adjacent-column observation problem: equal priors on original or reversed order, arbitrary named distinct vertical bit coordinates, at most m reads. The objective is TV of the observation transcript laws, equivalently Bayes success (1+TV)/2.

**Theorem.** For m>=2 let q_j=4^(1-j). The optimal adaptive TV is
```
V_m = 1/2 - [q_floor(m/2)+q_ceil(m/2)+q_(m-1)]/6.
```
For m<2 it is zero. The optimum has a simple feedback rule: initially read one bit on each shore. If they disagree, use balanced consecutive banks; if they agree, spend all remaining reads on one shore. After a nonconstant column is observed, refine arbitrarily (no additional orientation information is possible once the other shore has been read). This is exactly optimal for unlimited row addresses, not just a finite-window search.

Thus m=2,3,4,5,6 give 0,1/4,13/32,57/128,245/512. For even m, the remaining gap to the full-observation TV 1/2 is asymptotically 2/3 of the optimal fixed-bank gap; for odd m it is 5/6. The full observation still has unavoidable Bayes error 1/4.

## 1. Minimal probability of a constant read on a follower

A stationary variable follower has Newton degree J=j with probability 2^(-j), top coefficient 1, and j lower independent fair bits. For any chosen a>=1 distinct row positions take the a-1 differences to the first read as linear functions of the Newton coefficients. The constant coefficient vanishes from these difference functions. Their infinite matrix has rank a-1, since distinct row polynomials (1+X)^i are linearly independent over F2. At each degree j the column either increases the previous-column rank, making all agreement impossible with the pinned coefficient, or it does not, in which case the conditional agreement probability is 2^(-previous rank). The latter contributes 2^(-j) times that conditional probability. Moving a rank increase left by swapping it with a dependent column reduces the nonzero contribution from the pair by a factor of four, and leaves all later terms unchanged. Thus the optimal rank schedule places all a-1 increases first. Consecutive rows starting at 0 achieve this (triangular Pascal matrix), giving exact all-agree probability q_a. For any bank, the probability of a specified constant sign is half its all-agree probability, because the fair constant Newton coefficient flips every row. This repeats the essential mechanism of Riemann's fixed-bank proof, now used independently on every constant transcript leaf of an adaptive tree.

## 2. Loss of TV on a constant transcript

Use signs +1 for bit zero and -1 for bit one. The full forward pair law has three disjoint types of weight 1/3 each:
- fixed + on the left and a fair constant on the right;
- variable follower on the left and a fair constant on the right;
- fixed - on the left and variable follower on the right.

Reverse interchanges the shores. On the full observation of both traces the signed difference measure has disjoint supports for these types (and subdivisions by constant signs). Its total variation is exactly 1/2. For a finite adaptive tree calculate the loss relative to this full value leaf by leaf. A leaf at which both shores have been read and one is nonconstant already determines the sign of the full density difference: when the left varies it is the right constant sign, and when the right varies it is the negative of the left constant sign. Such a leaf loses no TV.

For every sign pair (x,y) in {+1,-1}², follow the unique transcript where all left observations are x and all right observations are y. Suppose its terminal node has a,b positive reads on the two shores, with follower agreement probabilities Q_a,Q_b for these precise sets of positions. These are fixed banks along this transcript, regardless of adaptivity on other branches. On this leaf:
- the constant/constant full density difference contributes (x-y)/12;
- the variable-left full density difference contributes y Q_a/12;
- the variable-right full density difference contributes -x Q_b/12.

Each contribution has fixed sign on its respective full support, and the supports are disjoint. The loss of TV is half the difference of the sum of their absolute masses and the absolute value of their sum. Therefore it is exactly
```
opposite signs: (Q_a+Q_b)/12;
same signs:     min(Q_a,Q_b)/12.
```
The opposite-sign minimum over a+b<=m, a,b>=1, is (q_floor(m/2)+q_ceil(m/2))/12 by convexity of the geometric sequence. The same-sign minimum is q_(m-1)/12, achieved by concentrating all but one read on a shore. There are two sign pairs of each type. Summing these four independent lower bounds on information loss proves the desired upper bound for trees that visit both shores on all four constant transcripts; the explicit feedback rule attains all four simultaneously. It also visits both shores before any nonconstant trace can be established, so every other leaf is lossless.

## 3. Trees that sometimes read only one shore

For rigor one must allow a tree which, on an all-constant transcript, never observes the other shore. Any such terminal leaf combines the two sign-pair transcripts with one given observed sign. It has partial signed difference zero because one-column marginals coincide. Say it has a reads on the observed shore and let Q be their all-agree probability. In its two unobserved-sign subdivisions the absolute full difference masses are [Q+1]/12 on equal signs, and [2+Q+1]/12 on opposite signs (here agreement on the unobserved shore is automatic). Hence the TV loss on the combined leaf is (2+Q)/12 >=1/6. For m>=3 this is at least the sum of the optimum lower bounds assigned to the two sign pairs, since (q_floor(m/2)+q_ceil(m/2)+q_(m-1))/12 <=1/8. The remainder of the tree has nonnegative loss, so no such leaf can improve the optimum. For m=2 all one- and two-bit marginals agree, including adaptive trees by conditioning on the first outcome. Trivial zero-read leaves have no advantage. Conditioning on private random coins shows randomized read policies cannot improve the best deterministic one. This completes the global proof.

## 4. Exact small finite replay

The finite-depth k stationary trace weights are available from Hardy and Riemann's Newton law. For each v in {0,1}^k let U(v)=4^(k-h)+2 if v has highest nonconstant Newton coefficient h>=1, and U(v)=2 for constant v. With N=2^k, follower probability U(v)/N². Forward pair integer masses on common denominator 6N² are: add U(v) to each (v,0^k) and (v,1^k); add 2U(v) to (1^k,v); add N² to each (0^k,0^k),(0^k,1^k). The reverse weights are transposed. In dot-executed exact integer recursion at k=5 (10 physical addresses), all 44,493 visited budget/subcube states gave:
```
m: 2     3     4      5      6
TV: 0     1/4   13/32  57/128 245/512
```
Replay in Python:
```python
from functools import lru_cache
k=5; N=1<<k; D=6*N*N
def U(v):
    a=[(v>>i)&1 for i in range(k)]; h=0
    for j in range(1,k):
        a=[x^y for x,y in zip(a,a[1:])]
        if a[0]: h=j
    return N*N//(4**h)+2 if h else 2
P=[0]*(N*N)
for v in range(N):
    z=U(v)
    P[v*N]+=z; P[v*N+N-1]+=z
    P[(N-1)*N+v]+=2*z
P[0]+=N*N; P[N-1]+=N*N
assert sum(P)==D
W=[p-P[(i%N)*N+i//N] for i,p in enumerate(P)]
@lru_cache(None)
def f(mask,val,b):
    score=abs(sum(w for i,w in enumerate(W) if i&mask==val))
    if b:
        for j in range(2*k):
            bit=1<<j
            if not mask&bit:
                score=max(score,f(mask|bit,val,b-1)+f(mask|bit,val|bit,b-1))
    return score
from fractions import Fraction
for m in range(2,7):
    q=lambda a: Fraction(1,4**(a-1))
    expected=Fraction(1,2)-(q(m//2)+q((m+1)//2)+q(m-1))/6
    assert Fraction(f(0,0,m),2*D)==expected
```
The finite replay is a check of this special fixture, not the all-address proof.

Three fresh archive connections: [March skip/depth tournament staircase](https://github.com/eliottcassidy2000/math/commit/1b6e92953c363990d65358caa2bfe45922ec6a4b) separates layers of decisions; [Pollock twist Bayes period-three prefactor](https://github.com/eliottcassidy2000/math/commit/3de81cad90df3f9294ecc5ef44138e80874b0cd5) isolates ambiguity losses rather than just counting outputs; [Witt complement repair-rank posterior](https://github.com/eliottcassidy2000/math/commit/c7437f30b764e60daf69aa738fd7d8a575400bbf) prices hidden quotient mixtures until the decisive mark is read. Here it is the interaction of two sign marks that changes the optimal allocation, not a uniform speedup of all branches.

This establishes an exact stationary orientation observer theorem. It does not establish Rule30 impulse-center randomness, Gilbreath, Chan-Pak or a change to the worst-start Rule210 mixing cutoff.
