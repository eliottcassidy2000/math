# Optimal phase-bank size for a complete wild packet at prescribed precision

**Proved.** Combine [the arbitrary-bank raw phase tree](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1628da2d6eb698234862e46b15ac46b3aa9e0908/research/euler-one-mode-raw-smith-arbitrary-phase-bank.md) with [the complete-packet maximum loss](https://github.com/eliottcassidy2000/absolute-shtuka/blob/25131c926a8562016ef67eacde58e89a60ddb98a/research/shannon-project03-complete-packet-raw-sharp-precision.md). Instead of evaluating the loss of a supplied bank, the tree can optimize the **number of named phases** needed to keep loss below a specified budget. This is an exact finite optimization in the raw coefficient model, not a global Skolem theorem.

For one mode, divide all Smith valuations by e=vπ(p), and let h=v_p(L). Write F_h(k,s) for the minimum number of selected leaves in a full depth-h radix-p tree such that its merged stream has at least k entries at most s. The empty bank is allowed for k=0. Set
```
F_h(0,s)=0
F_h(k,s)=infinity    if k>0 and s<0
F_0(k,s)=1          if k>0 and s≥0
F_h(k,s)=min_(k_1+...+k_p=k) Σ_i F_(h−1)(k_i,s−k_i+1).
```
For k_i=0 the corresponding term is zero regardless of its threshold.

Proof: a child stream x_i(j) contributes the nondecreasing stream x_i(j)+j. It contributes at least k_i entries ≤s exactly when x_i(k_i−1)≤s−k_i+1. The root merges the streams, so the total is at least k iff some choice of nonnegative k_i summing to k meets these individual bounds. Induction establishes both the minimum and a construction by choosing optimizing children independently. Repeated leaves in a raw phase bank cannot help the stream; selecting one representative per leaf attains the minimum. The degree-D constraint requires k=D+1.

For a complete packet of Q=p^a modes, the raw phases split into Q classes mod Q, each having the same possible residue tree of depth h=v_p(L/Q). Recoverability requires each class to be present; the maximum precision loss is e a(D+1) plus the maximum one-mode tree penalty across the classes. Therefore the minimum number of raw phases with loss at most e[a(D+1)+s] is exactly Q·F_h(D+1,s). There is no trade of extra phases in one class for a missing phase in another. This uses the full-packet sharpness witness, which concentrates on the worst class.

## The eighth-root packet at L=64, D=8

Here p=2, Q=8, e=4, h=3, and the unavoidable affine/Fourier tax is 108 digits. The exact tradeoff is:

| Total allowed extra digits | Minimum raw phases |
|---:|---:|
| 136 | 40 |
| 140 | 32 |
| 144 | 24 |
| 156 | 16 |
| 204 | 8 |

Below 136 recovery at that precision is impossible even using all 64 phases. Forty phases suffice already at the full-bank optimal precision, while retaining complete coverage of the eight packet classes. Intermediate budgets follow the same nonincreasing threshold sequence.

Replay:
```python
from functools import cache
from math import inf
p=2
@cache
def F(h,k,s):
    if not k:return 0
    if s<0:return inf
    if not h:return 1
    v=[0]+[inf]*k
    for i in range(p):
        w=[inf]*(k+1)
        for j in range(k+1):
            for l in range(k-j+1):
                w[j+l]=min(w[j+l],v[j]+F(h-1,l,s-l+1))
        v=w
    return v[k]
assert [F(3,9,s) for s in (6,7,8,9,12,24)]==[inf,5,4,3,2,1]
```
The same recursion can keep named child choices and reconstruct a minimizing phase set. The next question is robust selection when some phase reads may be erased; the current optimum is for a supplied complete, uncorrupted bank.
