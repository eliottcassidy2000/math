# One fixed coupled sign read for the 37-clock quadrilateral

The [named sign-bank theorem](https://github.com/eliottcassidy2000/math/blob/9a592761596923ef595e001b1c31b7277793b2a0/research/gilbreath-period37-signed-four-cycle-color-decode.md) uses 22 available named colors for cyclic words and 34 for unordered bags, then picks a sign after seeing the colors. I consider a different constraint: **fix one subset of named colors in advance**, and read only the XOR of signs on the edges whose colors belong to that subset. Edges are counted with multiplicity. Together with the color report this one bit identifies the lift type. The sharp subset sizes are **23 for cyclic words, 51 for bags**. There are twelve optimal cyclic masks and a unique optimal bag mask. Reading costs one output bit; these optima price its fixed support.

For every mixed two-candidate fiber let D be the set of named colors with differing signs. Each of its four colors is distinct. A support S works exactly when |S∩D| is odd for every mixed fiber. Other fibers need no information. In particular, reducing the problem to nonempty overlap would miss the extra cost of cancellation.

All singleton equations force their variables to one. The residual cyclic system has 27 relevant variables and rank 16; the least weight on those variables is five, attained twelve times. For bags the residual system has 19 relevant variables and rank 19, and its only solution sets all 19 to one. Variables outside the mixed equations can always be dropped. This proves exactness by affine elimination and an exhaustive scan of just 2^11 residual assignments.

## Replay

In the linked four-cycle replay, append this block **inside** the loop for each value of `ordered`, after its construction of `agrees`. Masks are strings of binary coefficients encoded as integers. Bit zero is the right-hand side.

```python
V=sorted(set().union(*agrees)-forced)
B={}
for A in agrees:
    row=(1 ^ (len(A&forced)%2))
    for v in A-forced:
        row ^= 2 << V.index(v)
    while row>1:
        k=row.bit_length()-1
        if k not in B:
            B[k]=row
            break
        row ^= B[k]
    assert row!=1
n=len(V)
assert (n,len(B))==((27,16) if ordered else (19,19))
free=[i for i in range(1,n+1) if i not in B]
best=n+1; opt=[]
for k in range(1<<len(free)):
    x=sum(1<<i for j,i in enumerate(free) if k>>j&1)
    for i in sorted(B):
        if (B[i]&(x|1)).bit_count()%2:
            x |= 1<<i
    s={v for i,v in enumerate(V,1) if x>>i&1}
    if len(s)<best:
        best=len(s); opt=[]
    if len(s)==best:
        opt.append(s)
assert (len(forced)+best,len(opt))==((23,12) if ordered else (51,1))
if ordered:
    assert {46,65,67,73,107} in opt
else:
    assert opt==[set(V)]
```

The contrast with the adaptive named read is exact: a fixed parity mask must meet each local switch set **oddly**, not just hit it. This is an auxiliary signed-cover theorem, with no claim about actual prime-gap heights.
