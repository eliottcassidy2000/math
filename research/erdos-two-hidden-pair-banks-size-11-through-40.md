# Fixed two-pair query banks from eleven through forty sites

**Finite exact.** Extends the [ten-site optimum](https://github.com/eliottcassidy2000/math/blob/e5a28994492fc82104716ddd233a9bb0cd6192ea/research/two-hidden-pairs-ten-sites-optimal-mixed-parity-bank.md) and [excluded-layer argument](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md). We compute the optimal relative fixed distance at each size 11 through 40. A cut asks whether at least one of two hidden disjoint edges crosses it. The only repeated value between adjacent sizes in this range is **512/2047 at 23 and 24**. At 24 the optimal support shrinks to two cut sizes, at 25 it needs three again, and through 26–40 two suffice. The bank denominators below are minima for *permutation-invariant integer banks*, not claimed global minima.

## Exact certificate

A matching fails a cut iff the selected side is a union of its components. For two matchings the count of size-k cuts separating them is twice the single-matching failure count minus twice the number failing both. The latter is the corresponding coefficient of the component polynomial of their union, isolates included. After suppressing isolates, the eight union types are listed in the replay. They follow by classifying alternating paths and even cycles with two edges of each color, where a common edge is its own component. Symmetrization reduces cut and comparison mixtures to these tables. For each row of the certificate, the listed cut mixture separates every comparison with probability at least the displayed value, and the dual mixture detects every cut with probability at most that value. Strict dual slack excludes every unlisted cut size from any optimizer. Uniqueness of the symmetric mixture follows by invertibility of its square augmented binding system (verified below). Boundaries are about the fixed bank, not adaptive queries or true prime occurrence.

## Why the 23→24 tie is possible

One can delete a named site in any (n+1)-site bank and restrict every cut, preserving all comparisons of matchings on the other n sites. This proves monotonicity. A symmetric cut of smaller side k < (n+1)/2 restricts to two adjacent sizes k-1 and k, with probabilities k/(n+1) and 1-k/(n+1). A balanced cut of size (n+1)/2 restricts to only size (n-1)/2, since the two sides are identified. The formulas include empty cuts if needed.

At 23 the sole allowed sizes are 7, 8 and 11 with masses 11/89, 22/89, 56/89. The only 24-site cut sizes whose restrictions stay in these three classes are 8 and 12. Their necessary masses are 33/89 and 56/89, giving the exact restriction. At the integer level a 24-site size-eight orbit restricts bijectively onto the union of the 23-site size-seven and size-eight orbits. The balanced size-twelve orbit restricts bijectively to the size-eleven orbit. This transports the same 25,786,059-test symmetric optimizer, with 13 copies of the unbalanced cuts and 12 of the balanced ones. The saddle checks the extra comparisons actually using the new site.

This is the [marked size-change](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) distinction in a query bank: a fixed cut can branch into two smaller perspectives, while a balanced cut collapses to one after forgetting the side name. Compare the [Gilbreath deletion-mask atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-four-point-optimal-deletion-queries.md) for another setting where a deletion can merge or preserve observation types, but the actual query rules differ.

## Replay (Python 3, exact rationals)

Columns: n, size support, dual type indices (zero-based), primal masses, dual masses, optimum, smallest symmetric bank size, copies per distinct cut in that order.

```python
from fractions import Fraction as F
from math import comb, lcm
T = [(4,), (3,2), (2,2,2), (5,), (4,2), (3,3), (3,2,2), (2,2,2,2)]
data = """11 2,3,5 0,1,2 10/469,165/469,42/67 122/469,158/469,27/67 1296/5159 5159 2,11,7
12 3,4,6 0,1,2 64/313,81/313,168/313 74/313,134/313,105/313 864/3443 17215 16,9,20
13 3,4,6 0,1,2 21/232,35/116,141/232 61/232,9/29,99/232 189/754 132704 42,56,47
14 4,5,7 0,1,2 441/1289,98/1289,750/1289 320/1289,474/1289,495/1289 4200/16757 368654 126,14,125
15 4,5,7 0,1,2 490/2811,616/2811,1705/2811 254/937,254/937,429/937 704/2811 328887 42,24,31
16 4,5,8 0,1,2 220/5623,2048/5623,3355/5623 1674/5623,946/5623,3003/5623 1408/5623 4605237 99,384,427
17 5,6,8 0,1,2 462/1675,168/1675,209/335 94/335,386/1675,819/1675 7128/28475 740350 33,6,19
18 5,6,9 0,1,2 81/770,117/385,13/22 10/33,8/55,91/165 234/935 8063440 99,132,196
19 5,6,9 0,1,2 39/2552,875/2552,819/1276 317/957,15/319,595/957 4550/18183 108807072 143,1375,756
20 6,7,10 0,1,2 195/1072,15/67,637/1072 83/268,8/67,153/268 637/2546 30470528 143,88,196
21 6,7,10 0,1,2 539/8208,275/912,2597/4104 1/3,1/27,17/27 385/1539 827169408 1001,2145,1484
22 7,8,11 0,1,2 1331/4925,121/985,2989/4925 312/985,458/4925,2907/4925 1232/4925 2977930800 4719,1144,5124
23 7,8,11 0,1,2 11/89,22/89,56/89 30/89,2/89,57/89 512/2047 25786059 13,13,12
24 8,12 0,2 33/89,56/89 826/2403,1577/2403 512/2047 25786059 13,12
25 8,9,12 0,1,2 2574/13573,2431/13573,1224/1939 4636/13573,82/13573,1265/1939 84864/339325 148285025 26,13,18
26 9,13 0,2 715/1786,1071/1786 3986/11609,7623/11609 128418/513475 78048200 10,9
27 10,13 0,2 4719/8969,4250/8969 21544/62783,41239/62783 302804/1210815 1058252310 66,25
28 10,14 0,2 7007/16292,9285/16292 4192/12219,8027/12219 45836/183285 21785988240 714,619
29 11,14 0,2 273/482,209/482 248/723,475/723 15730/62901 37383322320 612,209
30 12,15 0,2 455/566,111/566 3493/10188,6695/10188 6157/24621 14632752720 136,37
31 12,15 0,2 23660/38993,15333/38993 13370/38993,25623/38993 8766144/35054707 205595856555 884,269
32 13,16 0,2 4480/5221,741/5221 23269/67873,44604/67873 1173744/4693679 27528427335 68,13
33 13,14 0,2 10906/38141,27235/38141 26141/76282,50141/76282 39028717/156072972 6246040339440 3116,5447
34 14,17 0,2 1156/1267,111/1267 3040/8869,5829/8869 324122/1296141 492779846790 323,37
35 14,15 0,2 487/1320,833/1320 113/330,217/330 30863/123420 3062346408000 487,595
36 15,16 0,2 8864/9431,567/9431 3231/9431,6200/9431 1323040/5290791 3281930565210 554,27
37 15,16 0,2 136/301,165/301 103/301,198/301 47344/189329 352328015970 17,15
38 15,16 0,2 2/71,69/71 97/284,187/284 1012/4047 549230672880 1,24
39 16,17 0,2 2431/4547,2116/4547 1555/4547,2992/4547 10391216/41555033 10086653160090 143,92
40 16,17 0,2 391/3911,3520/3911 1335/3911,2576/3911 26813216/107227887 43379041685850 69,440"""

def cn(n,k):
    return comb(n,k) if 0 <= k <= n else 0

def p(n,k,t):
    q = [1]
    for c in t:
        z = [0]*(len(q)+c)
        for j,v in enumerate(q):
            z[j] += v
            z[j+c] += v
        q = z
    return sum(v*cn(n-sum(t),k-j) for j,v in enumerate(q))

def rank(M):
    M = [list(map(F,r)) for r in M]
    i = 0
    for j in range(len(M[0])):
        k = next((k for k in range(i,len(M)) if M[k][j]),None)
        if k is None: continue
        M[i],M[k] = M[k],M[i]
        for k in range(i+1,len(M)):
            r = M[k][j]/M[i][j]
            M[k] = [a-r*b for a,b in zip(M[k],M[i])]
        i += 1
        if i==len(M): break
    return i

old = None
ties=[]
for line in data.splitlines():
    n,K,R,u,d,v,m,mu = line.split()
    n,m = int(n),int(m)
    K,R = [list(map(int,x.split(","))) for x in (K,R)]
    u,d = [list(map(F,x.split(","))) for x in (u,d)]
    v = F(v)
    mu = list(map(int,mu.split(",")))
    A = {(i,k): F(2*(p(n,k,(2,2))-p(n,k,t)),cn(n,k))
         for i,t in enumerate(T) for k in range(n//2+1)}
    assert min(u+d)>0 and sum(u)==sum(d)==1
    assert all(sum(x*A[i,k] for x,k in zip(u,K))>=v for i in range(8))
    s = {k:sum(y*A[i,k] for y,i in zip(d,R)) for k in range(n//2+1)}
    assert all(z<=v for z in s.values()) and [k for k,z in s.items() if z==v]==K
    assert rank([[A[i,k] for k in K] for i in R]+[[1]*len(K)])==len(K)
    w = [x/(cn(n,k)//(2 if 2*k==n else 1)) for k,x in zip(K,u)]
    assert lcm(*(x.denominator for x in w))==m
    assert [m*x for x in w]==mu and (m*v).denominator==1
    if old==v: ties.append(n)
    old=v
assert ties==[24]
```

**Unresolved:** whether the two comparison types indexed 0 and 2 suffice at *all* n≥26, and which of these symmetric optima are also the smallest attaining banks without symmetry.
