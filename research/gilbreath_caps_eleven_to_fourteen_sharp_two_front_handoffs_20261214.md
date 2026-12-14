# Sharp lifetimes at caps eleven through fourteen

For every dyadic cycle length P≥8, the time to zero maximized over each cap 11,12,13,14 is **3P−2**. The pulse (11,4,5,1) works for caps 11–12 and (13,5,2,1) for 13–14. These are cyclic-tape results, not bounds on prime gaps.

## Upper bound

Apply the [8/9 session's cap-halving recurrences](https://github.com/eliottcassidy2000/abstract-structures/blob/d9d2dd8dadab7da097460d228368b23482ef3726/abstract-concepts/gilbreath-sharp-caps-eight-nine-dyadic-lifetime.md): L(2k)≤max(L(k),P−1+L(k−1)); L(2k+1)≤max(P,P−1+L(k−1),P−2+L(k)). With L(2)≤P, L(3)=2P−2 and L(4)=L(5)=L(6)=2P−1 from that chain of results, the recurrence also gives L(7)≤3P−4. Substitution yields each upper bound.

## A two-ended finite certificate for every period

Start with a four-site seed v on the zero-padded integer tape. At time t its support lies in [−t,3]. Put G(a)_j=|a_j−a_{j−1}|, with a_{−1}=0. The first w+3 sites of the moving left end are G^t(v padded with zeros); the last four sites of the stationary right end, read backwards, are G^t(reverse(v)). These two registered words evolve autonomously in a finite state space. The remaining middle needs only a cap: if the moving coordinate w is always ≤B then so are all coordinates to its right by induction.

At t=P−4 the support interval fills the cycle without earlier interaction. Its left end is site 4 mod P, preceded by the three sites 1–3 from the stationary right end. Reverse the first three entries of the right word, append the left word, and take three ordinary differences. The output starts at site 1 and contains every potential >B output, since the left-word indices ≥w are capped and the right buffer itself is ≤B. Elsewhere all values are ≤B, and odd parity at row P−1 forces them to be 1 for B≤2. Indeed all four seeds have odd sum and the binomial coefficients at depth P−1 are odd.

| Seed | B | w | Pair preperiod, period (not necessarily minimal) | Row P−1 entries above 1 |
|---|---:|---:|---|---|
| (11,4,5,1) | 2 | 5 | 5,8 | (1,9),(2,7),(3,3),(4,3) |
| (13,5,2,1) | 2 | 6 | 5,16 | (1,11),(2,7),(4,3) |
| (4,3,1,1) | 1 | 4 | 3,8 | (1,3) |
| (5,3,0,1) | 1 | 5 | 4,8 | (1,3) |

For P≥16 the splice uses t≡12 mod 16, in the periodic tail. P=8 is tested separately below. Subtract one and halve the two upper rows: they are the other two seeds up to shift. Each of those hands off to a single binary spike, whose lifetime is P by the binary Pascal rule. Thus total time is (P−1)+(P−1)+P.

```python
cases=[
 ([11,4,5,1],2,5,5,8,[(1,9),(2,7),(3,3),(4,3)]),
 ([13,5,2,1],2,6,5,16,[(1,11),(2,7),(4,3)]),
 ([4,3,1,1],1,4,3,8,[(1,3)]),
 ([5,3,0,1],1,5,4,8,[(1,3)]),
]
def step(a):
    return [abs(y-x) for x,y in zip([0]+a,a)]
def diff(a):
    return [abs(x-y) for x,y in zip(a,a[1:])]
for v,B,w,u,h,target in cases:
    l,r=v+[0]*(w-1),v[::-1]
    states=[(l,r)]
    for t in range(u+h):
        assert l[w]<=B
        l,r=step(l),step(r)
        states.append((l,r))
    assert states[u]==states[u+h]
    l,r=states[u+(12-u)%h]
    assert max(r[:3])<=B
    a=r[:3][::-1]+l
    for _ in range(3):
        a=diff(a)
    assert [(i,x) for i,x in enumerate(a,1) if x>1]==target
    a=v+[0]*4
    for _ in range(7):
        a=[abs(x-y) for x,y in zip(a,a[1:]+a[:1])]
    assert [(i,x) for i,x in enumerate(a) if x>1]==target
```

Three archive transfers: the [Rule 30 wrap-prefix atlas](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/01-canon/theorems/THM-3493-rule30-dyadic-wrap-atlas.md) keeps a physical boundary register; here the reflected stationary suffix determines the wrap. [Induced square-sum prefixes in Moore charts](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/05-knowledge/results/moore57_thirteen_20261125/MOORE-CHART.md) retain exterior contacts rather than just the internal path; here every live cone explicitly keeps the exterior three-site buffer. The [Fibonacci/phyllotaxis sampler](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/04-computation/fibonacci_resonance_deep.py) compares distinct modular projections; here the moving-prefix period alone is insufficient and must be paired with the stationary suffix.
