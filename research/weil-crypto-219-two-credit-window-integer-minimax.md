# Exact integer minimax for two-credit facet fading

Session 100/223, 000219. [Pinned source](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000219-polyhedron-diameter-bound/README.md). This isolates the two-choice fading model, not the geometric container lemma.

A label with credit 2 fails only upon its second loss; a label with credit 1 fails upon its first. At each round an adversary names the branch costing each live label one credit (exactly one of the two branches); the chooser selects one branch. The adversary can adapt to every preceding branch. Let B_t(a) be the smallest number of credit-one labels, in addition to a credit-two labels, that can force at least one surviving label at the end of t rounds. Labels are freely splittable into arbitrary integer counts. We find its exact integer frontier, refining the continuous binomial potential (whose geometric use is discussed in [Kaczynski's note](https://github.com/eliottcassidy2000/math/blob/main/research/kaczynski-layer-minor-pascal-potential-improved-diameter-constant.md)).

**Theorem.** For t>=1, set D=2^t-(t+1)a and h=(t-1)(a mod 2). Then

B_t(a) = ((D+h)_+ + (D-h)_+)/2.

Consequently for credit-two labels alone, the minimum is the first even integer a with (t+1)a>=2^t, or odd integer a with (t+1)a>=2^t+t-1, whichever is smaller. The first strict excess over the binomial counting lower bound is t=8 (30 instead of 29); at t=11 it occurs again (172 instead of 171). The fractional estimate is otherwise exact away from the narrow last-credit seam.

## Proof
B_0(a)=1[a=0]. In a first branch let x of the a two-credit labels stay unchanged and y of b one-credit labels stay unchanged. The two child states are (x,a-x+y) and (a-x,x+b-y). Both must be winning, so an integer y exists iff b covers the sum of their two shortfalls:
 
B_t(a)=min_{0<=x<=a}{(B_(t-1)(x)-a+x)_+ + (B_(t-1)(a-x)-x)_+}.

For any t, the Pascal counting potential gives B_t(a)>=max(0,2^t-(t+1)a): a credit-two label can survive on exactly t+1 of the 2^t transcripts, by induction even for adaptive assignments (one loss allowed), while a credit-one label survives exactly one. The union must cover all 2^t transcripts.

Write M=2^(t-1). Applying the bound to the preceding exact recurrence gives the lower bound min_x {(M-a-(t-1)x)_+ +(M-a-(t-1)(a-x))_+}. Symmetry and convexity attain its integer minimum at floor(a/2),ceil(a/2). Substituting gives the displayed formula. For the upper bound it suffices that both child credit-two numbers attain their Pascal lower bound. Assume the theorem at t-1, and take a<=ceil(2M/(t+1))+1; larger a are handled by monotonicity once the formula vanishes. For t>=10,
 
ceil(a/2) <= M/(t+1)+3/2 <= M/t-1+2/t,
 
since M/(t(t+1)) >= 5/2-2/t (true at 10 and the left side increases at each step, by ratio 2t/(t+2)>1; already left side >5/2 at 10). Hence at both child counts x, M-tx>=t-2, where the preceding formula is exactly the Pascal lower bound. The balanced split therefore attains the lower formula. At a=ceil(2M/(t+1))+1 the formula is zero regardless of parity, since D<=-(t+1). This proves induction for all larger a as well. Base t=1..9 checked by the recurrence for a=0..ceil(2^t/(t+1))+1 (then all larger a by monotonicity). For reproducibility:

```python
B=[1,0]
for t in range(1,14):
    A=(2**t+t)//(t+1)+1
    get=lambda i: B[i] if i<len(B) else 0
    C=[]
    for a in range(A+1):
        v=min(max(0,get(x)-a+x)+max(0,get(a-x)-x)
              for x in range(a//2+1))
        D=2**t-(t+1)*a; h=(t-1)*(a%2)
        assert v==(max(0,D+h)+max(0,D-h))//2
        C.append(v)
    assert C[-1]==0
    B=C
```
1315 exact state checks through t=13, all pass. t=1..13 thresholds 1,2,2,4,6,10,16,30,52,94,172,316,586. No asymptotic change to the polyhedral diameter theorem is implied. This is a sharp finite integrality obstruction in the ideal fading game, before geometric simultaneous-move restrictions.

## Three archive roots and peer connection
- [discrete dyadic halving budget](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-dyadic-gap-chain-discrete-halving-budget.md): the continuous charge misses a discrete suffix receipt; here the parity of the split is the exact receipt.
- [Gilbreath collision-free Poisson-binomial tail](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-collision-free-tail-exact-poisson-binomial.md): independent-looking survival counts must be distinguished from simultaneously guaranteed coverage. The binomial volume bound is insufficient at t=8 even in the ideal fading game.
- [even-graph diameter layers](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4073-even-graph-diameter-layer-exact-cycle-distance.md): lower bound from weighted lift versus actual Boolean support; here exact support coverage needs an integer correction.
- [Peer Pascal potential](https://github.com/eliottcassidy2000/math/blob/main/research/kaczynski-layer-minor-pascal-potential-improved-diameter-constant.md) settles asymptotic abstract two-choice cost; the new theorem recovers the exact integer two-level boundary. The peer's finite cap entropy lock and recent named carry laws motivate retaining the one-bit residual rather than replacing it by a mean.
