# A binary digit automaton for exact Pascal pooling budgets

The [prime-wall interval formula](gilbreath-prime-wall-pascal-interval-query-mod8-and-higher.md) prices a depth-`2^r` apex modulo `2^(alpha+2)` by half the number of nonzero prefix jumps modulo `2^alpha`, across overlap rows m=0,...,2^r-1. This is the independent-row oracle with actual anchored-wall parity; it does not compute prime gap heights. The same coefficient count prices the unrestricted overlap oracle one digit lower.

Here is a finite algorithm for *every* fixed precision, and it proves that the depth-doubling budget has a rational generating function in r. Use the Cartier digit extraction method of [Rowland and Yassawi](https://arxiv.org/abs/1310.8635). With y marking row and x marking position, the signed jumps are coefficients of F=(1-x)/Q, Q=1-y-xy; sign does not matter for counting. Put h=2^(alpha-1), initial P=(1-x)Q^(h-1), and represent a state by P/Q^h modulo 2^alpha. A digit pair (a,b) moves P to Lambda_(a,b)(P Q^h), where Lambda selects monomials at (x,y) exponents (2i+a,2j+b) and sends them to (i,j).

Indeed Q^2 agrees with Q(x^2,y^2) mod 2, and taking a 2^s-th power raises that congruence to mod 2^(s+1) by repeated squaring. Thus Q^(2h)=Q(x^2,y^2)^h mod 2^alpha and digit extraction gives the indicated transition. Both coordinate degrees of P stay at most h, so the transition graph is finite. Test the constant term for nonzero. Counting all length-r strings in the four digit pairs counts nonzero jumps in the 2^r by 2^r square. Exactly one nonzero is missing: the last jump of row 2^r−1 at x-index 2^r. Add one and divide by two to get the query budget. Counts are outputs of powers of a finite integer transition matrix (plus the constant correction); hence rationality.

At alpha=3 (apex mod 32 on the anchored parity model), there are 54 reachable numerator states, including zero, without any minimization. At depths 8,16,32,64,128 the exact budgets are 20,69,238,814,2758. They can be reproduced by the following plain Python:

```python
from collections import Counter
def run(alpha, rounds):
    mod, h = 1 << alpha, 1 << (alpha - 1)
    def mul(A,B):
        D=Counter()
        for (x,y),u in A.items():
            for (s,t),v in B.items(): D[x+s,y+t] += u*v
        return {k:v%mod for k,v in D.items() if v%mod}
    def key(A): return tuple(sorted(A.items()))
    Q={(0,0):1,(0,1):-1,(1,1):-1}
    P={(0,0):1,(1,0):-1}
    H={(0,0):1}
    for _ in range(h-1): P=mul(P,Q)
    for _ in range(h): H=mul(H,Q)
    states=[key(P)]
    index={states[0]:0}
    transitions=[]
    for A in states:
        B=mul(dict(A),H)
        edges=[]
        for a in range(2):
            for b in range(2):
                nxt=key({(x//2,y//2):v for (x,y),v in B.items()
                         if x%2==a and y%2==b})
                if nxt not in index:
                    index[nxt]=len(states)
                    states.append(nxt)
                edges.append(index[nxt])
        transitions.append(edges)
    vec=Counter({0:1})
    out=[]
    for _ in range(rounds):
        out.append((1+sum(n for i,n in vec.items()
                         if dict(states[i]).get((0,0),0)%mod))//2)
        nxt=Counter()
        for i,n in vec.items():
            for j in transitions[i]: nxt[j]+=n
        vec=nxt
    return len(states),out
assert run(3,8)==(54,[1,2,6,20,69,238,814,2758])
```

## Closed recurrence through modulus 64 at the anchored apex

Write B(r) for the budget, and E for shifting r to r+1. For alpha=1,2,3,4 the automata have 3, 11, 54, 292 states respectively, and certify
`(E-1)(E-3)^alpha B(r)=0` for all r>=alpha-1.
Thus after at most three initial depths these budgets are a constant plus 3^r times a polynomial of degree at most alpha-1. This is a proved fixed-precision recurrence, not a claim for every alpha.

Finite certificate (the output affine correction adds one state): check the first n+1 values of the recurrence residual starting at r=alpha-1, where n is the state count. Cayley–Hamilton on the transition matrix augmented by a 1 block then forces every subsequent value to be zero. The following was checked with independent integer transition code and can be appended to the replay above:

```python
for alpha in range(1,5):
    states, budget=run(alpha,600)
    residual=[b-a for a,b in zip(budget,budget[1:])]
    for _ in range(alpha):
        residual=[b-3*a for a,b in zip(residual,residual[1:])]
    certificate=residual[alpha-1:alpha+states]
    assert len(certificate)==states+1 and not any(certificate)
```
