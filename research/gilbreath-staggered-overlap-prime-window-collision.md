# Staggered overlap totals miss a Gilbreath cone's orange status

Slack seed: https://app.slack.com/archives/C0CR5PHT4LR/p1797386119369309

Let row r+1 be the absolute differences of row r. Let S_r be its mass, E_r its two endpoint values summed (only used for rows of length at least two), and O_r^e the sum of min(a_i,a_{i+1}) over edges with left index i congruent to e mod 2, starting at zero.

At every fold, S_{r+1}=2S_r-E_r-2(O_r^0+O_r^1). Thus an exact global read under staggered pooling is the one *weighted endpoint flux* B=Σ_{r=0}^{t-1} 2^{t-1-r} E_r; once t, S_0 and the overlap totals are given, this one integer determines the entire final mass. Equivalently the contribution with normalization by 2^t uses weights 2^{-1-r}. To detect cap violation it is enough to compare B against the threshold defined by the other registers, not to reconstruct all endpoints. The identity does not yet bound B for the anchored prime array.

The following two actual consecutive-prime windows have the same top endpoints 5,7, total half-gap mass 33, top parity word 111101 (hence identical Rule 90 / triangular XOR), and identical left/right staggered overlap sums at *every* depth:

```
50857 50867 50873 50891 50893 50909 50923
65257 65267 65269 65287 65293 65309 65323
5 3 9 1 8 7   |   5 1 9 3 8 7
2 6 8 7 1   |   4 8 6 5 1
4 2 1 6   |   4 2 1 4
2 1 5   |   2 1 3
1 4   |   1 2
3   |   1
Staggered sums: (11,4), (9,7), (3,1), (1,1), (1,0).
```

The first apex is 3, the second 1. Their unscaled weighted endpoint fluxes are 505 and 507: E=(12,3,10,7,5) versus (12,5,8,5,3), respectively. (Weights 16,8,4,2,1.) The two runs have the same left endpoint at depth four; the right endpoint supplies the distinguishing height. This is an interior-cone test, not a counterexample to Gilbreath or a claim that staggered pooling plus other marked comparisons cannot work.

Replay with trial division:
```python
P = [[50857,50867,50873,50891,50893,50909,50923],[65257,65267,65269,65287,65293,65309,65323]]
def prime(x):
    from math import isqrt
    return x>1 and all(x%d for d in range(2,isqrt(x)+1))
def read(p):
    assert [x for x in range(p[0],p[-1]+1) if prime(x)] == p
    a=[(y-x)//2 for x,y in zip(p,p[1:])]
    R=[a]
    while len(R[-1])>1:
        a=R[-1]
        R.append([abs(x-y) for x,y in zip(a,a[1:])])
    a=R[0]
    O=[tuple(sum(min(b[i],b[i+1]) for i in range(e,len(b)-1,2))
             for e in range(2)) for b in R[:-1]]
    B=sum(2**(len(R)-2-r)*(b[0]+b[-1]) for r,b in enumerate(R[:-1]))
    assert R[-1][0] == 2**(len(R)-1)*sum(a)-B-sum(
        2**(len(R)-1-r)*sum(o) for r,o in enumerate(O))
    return (a[0],a[-1],sum(a),[x%2 for x in a],O),B,R[-1][0]
x,y=map(read,P)
assert x[0]==y[0] and (x[2],y[2])==(3,1) and (x[1],y[1])==(505,507)
```
