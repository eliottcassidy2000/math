# Exact tree-tail certificate: 7.6% linear prescribed-duration mode

2026-12-25. Extends [uniform tilted mode](https://github.com/eliottcassidy2000/math/commit/327847d9f1956739b43c90ce73e92f58618dbf0d), Hadamard's 1/25 and 1/16 certificates, and [Heraclitus's independent uniform-tilt treatment](https://github.com/eliottcassidy2000/each-problem/commit/24744a632bd3876fb4c4661bc555e1affada0469). Pinned primary source [Plasma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/two_largest_classes.tex).

**Theorem:** For every integer n>=10^12 and 1<=k<=19n/250, the unique mode of R_k conditional on S_n=2n is -1 mod 3^k. This is a 7.6% linear prefix, not full depth. Here S_k is the sum of k independent positive geometric gaps and R_k=sum_{i<=k} 3^(i-1) 2^(-S_i) mod 3^k.

## Tilt certificate
Use the excess weight w^e rather than the previous z^e 2^-e, so w=z/2. Put w*=2599/5000, U=1553/1000, E=40, K=101. For all 1/2<=w<=w*, induction will give D_k(w,v)<=C_k(w)<U, with strict nonleader factor <= U-1+w-w^4 <= U-1+w*-w*^4 < .9998 (the other factors w,U-1 are smaller). Use the exact common-prefix tree argument of the preceding note.

Enumerate all retained vertices of the negative-one inverse tree, omitting the root loop, d<=K and e<=E. There are 5,551,146, max depth 47. Their counts by exact excess 0..40 are:
    1, 0, 1, 0, 1, 1, 2, 2, 5, 7, 10, 14, 22, 36, 54, 70, 105, 158, 251, 376, 560, 828, 1253, 1856, 2822, 4188, 6329, 9573, 14302, 21390, 32056, 48114, 72090, 108423, 162538, 243818, 365589, 548410, 822721, 1232995, 1850175
Among nonterminal retained parents, the first omitted child's excess is 41 at 1850049 parents and 42 at 1850175 parents. The first omitted children over any such parent have excess increasing by 2 (the integrality test fixes gap parity). Their total weights, summed over all parents, are exactly
    B = (1850049 w^41 + 1850175 w^42)/(1-w²).
Replay pseudocode:
```python
stack=[(1,0,0)]
cnt=[0]*41; first=[0,0]; maxd=0
while stack:
    y,d,e=stack.pop()
    cnt[e]+=1; maxd=max(maxd,d)
    if d==101 or y%3==0: continue
    g=3 if d==0 else y%3
    while e+g-1<=40:
        stack.append(((2**g*y+1)//3,d+1,e+g-1))
        g+=2
    first[e+g-1-41]+=1
```
All arithmetic is exact integer. At each first omitted child of positive depth, the total continuation weight at a specified remaining depth j is at most U by induction on smaller j, since that child has depth >=1. There are at most K possible j for depth <= min(K,k); the omitted weight there is bounded by K U B. This cutoff avoids any appeal to an unproved same-depth bound at the root. For depth>K use the independent arithmetic size bound of the inverse tree: at d,t at most (d+1)2^t/(2*3^d) odd vertices, each weighted w^(t-d). For d<t<=6d bound the sum by (5/2)d(d+1) a^d, where a=(2/3)(2w)^5. For t>6d the geometric Chernoff argument at 5/3 gives b^d with b=(3/5)^5/(1-5w/3). Both a,b<1 for w<=w*.

Let D=K+1 and
    Tail = (5/2) a^D [D(D+1)/(1-a)+(2D+1)a/(1-a)^2+a(1+a)/(1-a)^3] + b^D/(1-b).
Then C_k(w)<=W(w)+K U B(w)+Tail(w), W=sum cnt[e] w^e. All terms increase with w. Exact rational calculation at w* (reported decimal values rounded downward):
    W=1.551305010790...
    KUB=.001350676372...
    Tail=.000065495858...
    Total=1.552721183022... <1.553.
Thus the simultaneous induction closes at every k. The three-vertex competitor factor U-1+w*-w*^4=.999796261519... <.9998. At no point is a finite-depth approximation assumed exact for the omitted tree.

## Exact likelihood comparison with finite error
For t=n/(2n-k-1), the likelihood ratio L(k+e)/L(k) is <=(2t)^e by its falling product. Dividing each factor by its initial value 2t gives (1-j/n)/(1-j/(2n-k-1)), >=1-j/n for 0<=j<n, so for e<=n their product is at least 1-e(e-1)/(2n). For e>n (impossible duration) the same difference bound is trivial. Hence the one-sided error for any residue v is
    0 <= D_k(t,v) - 2^k P_{n,k}(v)/L(k) <= (U/(2n)) max_{e>=0} e² (t/w*)^e.
If k<=19n/250 and n>=10^6, the ratio t/w* <= (1000000/1923999)/w* <99991/100000 (exact rational). Since max_{x>=0} x² exp(-δx)=4 exp(-2)/δ²<1/δ², with δ=9/100000, the error is <= U/(2n δ²). At n>=10^12 this is <.000096, below the tilted leader's absolute gap .0002 (leader mass >=1). The one-sided error suffices: competitors can only lose weight in the exact duration rule. This proves the finite threshold.

The threshold is conservative. A stronger tree majorant or more distinguished lost vertices would improve the 7.6% regime; already the retained root mass alone at w=.52 lies very close to the simple three-vertex criterion. This is still a residue distribution theorem, not convergence of physical Collatz starts. 
