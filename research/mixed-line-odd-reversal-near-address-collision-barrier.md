# Mixed-line odd-reversal menus: near-address collisions cannot spend a density budget

The [sublinear mixed-line selector](https://github.com/eliottcassidy2000/math/commit/f6c151f185598a39494c179360d9236d6a5c457f) peels the reversal register to invert an individual value. The same peel sharply bounds *pair collisions* between nearby addresses. This complements first-moment bit-reversal capacity bounds without presuming that representation counts equal distinct counts.

Write B(0)=1, B(2t+1)=B(t), B(2t)=B(t)+t+(t mod 2) for t>=1 in the even recursion (the equation holds at t=0 too). Fix a finite menu
```
F_i(n)=A_i n+h B(n)+E_i(1-n mod 2)+C_i,  n>=0
```
with integral A_i>0 and common positive odd h. For any ordered pair of forms and any d>=1, the number of n below X for which F_i(n)=F_j(n+d) is at most
```
2 d (1+floor(log_2(X+d))).
```
In particular for d<=W<=X the total number of such collisions per pair of forms is O(W² log X). This conclusion holds even for identical forms, where it bounds self-collisions of distinct addresses. At d=0 distinct A_i give at most two collisions; equal A_i may of course agree throughout one parity, which must be deduplicated separately.

## Proof

Write k-1 for the highest binary bit where n and n+d differ. The two addresses have the same high quotient:
```
n=2^k u+r, n+d=2^k u+s,
r<2^(k-1)<=s=r+d<2^k.
```
For each k there are at most d possible r, irrespective of X. The peel identity is
```
B(2^k u+r)=B(u)+a_r u+b_r+J_r(u mod 2),
a_r = sum_(j=0)^(k-1) (1-r_j) 2^(k-1-j),
J_r=1-r_(k-1).
```
Here r_j are the suffix bits and b_r is a constant depending only on r. The formula follows by repeatedly removing the least significant bit in the defining recursion. The summands t from a zero digit contribute the displayed reversed complement; only the top removed digit can contribute an extra u parity. Crucially r -> a_r is a permutation of [0,2^k).

Subtract the two F expressions. B(u) cancels, and the coefficient of u is
```
M=2^k(A_i-A_j)+h(a_r-a_s).
```
It is nonzero: if zero, odd h makes 2^k divide a_r-a_s, impossible for distinct r,s in their common suffix range. All remaining terms are a constant plus a possible multiple of u mod 2, because k>=1 fixes both original parities. Consequently there is at most one u for each parity, irrespective of which of those u is nonnegative or has the required parity. Summing the at most 2d candidates per bit level proves the bound. At d=0, subtracting forms directly proves the asserted separate case.

Since A_i>0 and h B(n)>0, all addresses of values <=T are O(T) for a fixed menu. Taking W=o(sqrt(T/log T)) gives o(T) near-address pairs. Deleting all representations involved in such collisions costs at most twice that number. Thus if a fixed menu's gross capacity exceeds the required population but coverage still fails by a positive density, the discrepancy cannot be charged to collisions of addresses separated by <=W alone. A positive-density collision correction requires longer-range competition or exact common parity forms. This is not a bound on *all* collisions.

## Physical triangle profile

For the mixed triangle line
```
H(L,R)=12LR+6L+3R+3B(L)+3B(R)+(R mod 2)+2(L mod 2)-1,
```
fix L=i or R=i. The variable-address coefficients (A,E,C) are respectively
```
(12i+3,-1,6i+3B(i)+2(i mod 2)),
(12i+6,-2,3i+3B(i)+(i mod 2)+1).
```
They share h=3, and every A is distinct across the two shore families. A direct exact census tested the 18 forms i=0..8, n=0..65535, d=1..32: 10,368 ordered form/displacement banks; 5,601 collisions total, maximum 64 in one bank. E.g. the first L=0 self-collision is F(5)=F(7)=27. Reproducible pseudocode:

```python
from collections import defaultdict
N,W=65536,32
B=[1]
for n in range(1,N+W):
    t=n//2
    B.append(B[t]+(t+t%2 if n%2==0 else 0))
forms=[]
for i in range(9):
    forms += [(12*i+3,-1,6*i+3*B[i]+2*(i%2)),
              (12*i+6,-2,3*i+3*B[i]+i%2+1)]
vals=[[A*n+3*B[n]+E*(1-n%2)+C for n in range(N+W)]
      for A,E,C in forms]
total=peak=0
for v in vals:
    for w in vals:
        idx=defaultdict(list)
        for m,z in enumerate(w): idx[z].append(m)
        count=[0]*(W+1)
        for n,z in enumerate(v[:N]):
            for m in idx.get(z,()):
                if 1<=m-n<=W: count[m-n]+=1
        assert all(count[d]<=2*d*17 for d in range(1,W+1))
        total+=sum(count); peak=max(peak,max(count))
assert (total,peak)==(5601,64)
```

## Cross-topic dictionary

- [Local repair entropy barrier](https://github.com/eliottcassidy2000/math/commit/fa43279118b472844e954c7abf146a2328a61b22): common suffix data consume one register, and a high-order divisibility condition separates a nearby repair from a genuinely global competitor. Here reversed bits supply injective slopes instead of ternary divisibility.
- [Rule90 Smith clock](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a39494c179360d9236d6a5c457f/research/rule90-dyadic-pair-full-smith-lucas-prime-clock.md): valuation and order label a physical bank, rather than merely counting it. The highest differing bit labels a collision bank here.
- [Independent stock bits](https://github.com/eliottcassidy2000/math/commit/ffbb9e70f44ff2a6bd746cb7e4acf256015af6b5): two different signs can have the same scalar coefficient at a specific size; distinguish a collision at fixed address from a collision between different addresses.

A useful next question is to bound collisions with displacement comparable to T. The present theorem deliberately does not replace that global problem by a local one; it gives no all-order Chan–Pak coverage theorem.
