# Physical low-to-low occupation entropy is sharp throughout the critical logarithmic horizon

26 December 2026. The [greedy renewal cycle-density argument](https://github.com/eliottcassidy2000/math/commit/55cc2df8a7e6c816c29e8ee707f25863e9d14d80) proved sharp symbolic entropy near the population threshold. Does a simultaneous phase and integer-residue restriction cut that rate? At the logarithmic horizon used for cycle counting the answer is **no**: on one shared phase interval every final-low symbolic history has a literal positive integer lift, even requiring distinct states. We also remove the earlier Catalan restriction z<1/8 from the upper occupation count.

Let T(x)=(3x+1)/2^v2(3x+1) on positive odd x, alpha=log_2 3, beta=alpha-1, and fix 0<epsilon<1. Set h=floor(log_3(W/(100 ln W))). Define N(W,epsilon) as the number of positive odd starts x in [W,2W) whose first h successors remain >=W and of which at most epsilon h are >=2W. Let N_0 impose in addition T^h(x)<2W. Then

    lim_(W->infinity) ln N_0(W,epsilon)/ln W
     = lim_(W->infinity) ln N(W,epsilon)/ln W
     = [(beta+epsilon)ln(beta+epsilon)-beta ln beta-epsilon ln epsilon]/ln 3.

The lower bound even counts distinct-state windows. This is a finite-time counting theorem, not an all-height cycle-existence or convergence theorem. In particular no constraint valid for all such physical windows, including a literal phase/residue compatibility test, can improve the exponent of this particular local occupation count. A cycle-only constraint might still do so.

## 1. Terminal-modulus tariff without the Catalan cutoff

For a mechanical cumulative floor vector B_j=floor(phi+alpha j), phi in [0,1), let d_j=B_j-B_(j-1) in {1,2}, a_j=d_j-1, b=sum a_j=beta h+O(1). A legal symbolic history starts at i_0=0, and 0<=i_j<=i_(j-1)+a_j, with exponent e_j=d_j+i_(j-1)-i_j>=1. Let K count positive destinations.

The [exact common eigenfunction](https://github.com/eliottcassidy2000/each-problem/commit/0698bd4567b60008f192be1cbc4ff634128e3003) R^i, R=1/(1-z), gives the probability transformation from the greedy-renewal note: let G_j be independent geometric counts P(G_j=k)=z(1-z)^k, X_j=max(0,X_(j-1)+a_j-G_j), X_0=0. A history has probability z^K R^(i_h-b). Therefore the exact terminal charge needed for a valuation modulus is

    sum_histories z^K 2^i_h = R^b E[(2/R)^X_h].

For z>=1/2, 2/R<=1 so this is at most R^b. For z<1/2, couple upward with the stationary all-one process whose geometric parameter is q=z/(1-z), as proved previously; since (2/R)q=2z<1,

    E[(2/R)^X_h] <= (1-q)/(1-2z) = 1/(1-z)=R.

Thus every z in (0,1) gives a uniform charge at most R^(b+1). This replaces the positive-tail Catalan condition z<1/8 by a direct expectation estimate, valid for every finite input vector. The earlier physical phase argument applies unchanged: each of the O(h) corrected mechanical vectors supplies valuation words, each word fixes one residue mod 2^(E_h+1), and E_h=B_h-i_h. Each vector thus counts O((1+W/3^h) R^(b+1) z^(-epsilon h)) seeds. The factor from O(h) phase cells and W/3^h=O(ln W) is polylogarithmic. Minimize at z=epsilon/(beta+epsilon). This provides the asserted upper exponent for the entire range 0<epsilon<1. See [buffered phase charging](https://github.com/eliottcassidy2000/each-problem/commit/7e1cec9823c8c974a873d5561c3fa9cc79703e60) for the separated-wall construction used by that upper bound.

## 2. Symbolic final-low entropy for the whole range

For z<1/(1+beta) (equivalently k(z)=beta z/(1-z)<1), the mechanical discrepancy lets us extend the previous stationary comparison even when z>=1/2. Every suffix of length k of the deterministic input has sum a_j<=beta k+1. The reflected process has the exact Lindley expansion
    X_h=max(0,max_(1<=k<=h) sum_(j=h-k+1)^h (a_j-G_j)).
Choose t>0 sufficiently small that
    m=e^(t beta) E[e^(-tG)] = e^(t beta) z/[1-(1-z)e^(-t)] < 1,
possible because beta-EG=beta-(1-z)/z<0. The exponential Markov bound and union over suffix lengths give P(X_h>=l)<=e^t e^(-tl) m/(1-m) for l>0, uniformly in h and phi. Choose a fixed L with this bound <=1/2. On X_(h-1)<=L, a fresh G_h>=L+1 forces zero, giving P(X_h=0)>=(1-z)^(L+1)/2; h=0 is trivial. Hence Z_h(z)=sum_{i_h=0}z^K=R^b P(X_h=0) is within constant factors of R^b uniformly in mechanical phase.

The same differentiable tilted generating-function argument as in the earlier note now gives exponential concentration at k(z), for every z in this open range. Choosing e<epsilon and z=e/(beta+e), counting a narrow band around e, then letting e tend upward to epsilon gives the sharp final-low entropy
    H(epsilon)=(beta+epsilon)ln(beta+epsilon)-beta ln beta-epsilon ln epsilon
throughout 0<epsilon<1. This use of the complete mechanical suffix discrepancy is important: an arbitrary vector with only the global proportion b/h need not satisfy the uniform-bound claim for z>=1/2.

## 3. Literal lifting in the *same* buffered phase cell

Place the h phase walls -alpha j mod 1 for j=1,...,h in [0,1], together with endpoints. A largest complementary interval (l,u) has length Delta>=1/(h+1). Let J=[l+Delta/4,u-Delta/4]. Throughout J the uncorrected B_j is constant. J is separated from every wall (and the outer phase boundary) by at least Delta/4. Use one common physical start interval I=[W 2^(l+Delta/4), W 2^(u-Delta/4)], whose real length is >=W ln2/(2(h+1)). On this interval all uncorrected initial phases are in J.

Fix any legal symbolic path for this B_j with i_0=i_h=0. Its positive e_j determine one odd residue mod 2^(E_h+1), with E_j=B_j-i_j. In detail, 2^E_j T^j(x)=3^j x+C_j where C_0=0 and C_(j+1)=3 C_j+2^E_j. The terminal congruence
    3^h x+C_h == 2^E_h (mod 2^(E_h+1))
has one solution class since 3^h is odd. It implies all earlier oddness congruences: reduce the expansion for index h modulo 2^(E_j+1); all later summands vanish except the jth summand 3^(h-1-j)2^E_j. This forces 3^j x+C_j == 2^E_j mod 2^(E_j+1). Induction then gives the exact positive shortcut valuations e_j.

Since the terminal sheet is zero, 2^(E_h+1)=2^(B_h+1)<4*3^h. By the choice of h, the ratio
    |I| / 2^(E_h+1) > (100 ln2 ln W)/(8(h+1))
is bounded below by a constant exceeding one for large W. Thus *every* final-low valuation path has an odd positive representative in I. Distinct symbolic paths have distinct valuation vectors and cannot give the same seed. This is a single shared phase cell, not an existential choice of phase per word.

Logarithmic reality of the sheet labels: for such an x write phi=log_2(x/W). At time j,
    log_2(T^j(x)/W)=phi+alpha j-E_j+eta_j = i_j+{phi+alpha j}+eta_j,
where eta_j=sum_(k<j) log_2(1+1/(3 T^k(x))) is nonnegative. Consequently all physical states >=W without needing any prior correction bound. It follows eta_j<=h/(3W ln2)<Delta/4 for all sufficiently large W. The buffered phase margin now gives physical sheet floor exactly i_j at every j, including final zero. The actual high count is therefore exactly the symbolic K, no lost marks from rounding or phase changes.

By section 2, the sharp symbolic final-low exponent for this one mechanical phase cell is H(epsilon). The literal lifting transfers it to N_0, and since h/ln W->1/ln3, completes the lower bound.

## 4. No repeats in the lifted windows

In fact *any* positive odd trajectory with all states >=W through this horizon has no repeated state, for sufficiently large W. If it repeats with odd period r<=h and total exponent E, its exact cycle identity gives
    2^E-3^r = 3^r (exp(sum log(1+1/(3x_i)))-1)>0.
Since the right side is <=3^h 2h/(3W) <=2h/(300 ln W)<1 for sufficiently large W, it cannot be a positive integer. This elementary observation requires no deep irrationality exponent; it is only a short-horizon exclusion. In particular the physical lower bound does not rely on words that already repeat a state.

## 5. Replay

Exact integer terminal weights checked for all binary d-input words through length 12, z=1/10,2/5,1/2,3/5,4/5: 40955 cases. Literal final-low seed lifting checked 2861 words on four W banks. The phase interval selection uses real logarithms only to choose a well-separated input cell in this finite replay; all shortcut valuations and physical sheet tests use integers. The asymptotic proof does not depend on the replay.

```python
from math import log,log2,ceil,floor
checks=0
for h in range(13):
 for w in range(1<<h):
  for p,q in [(1,10),(2,5),(1,2),(3,5),(4,5)]:
   v=[1];b=0
   for t in range(h):
    a=(w>>t)&1;b+=a;u=[0]*(len(v)+a)
    for i in range(len(v)):
     for j in range(i+a+1):u[j]+=v[i]*(p if j else q)
    v=u
   n=sum(x*(1<<i) for i,x in enumerate(v))*(q-p)**b
   d=q**(h+b)
   assert n*(q-p)<=d*q if 2*p<q else n<=d
   checks+=1
assert checks==40955
total=0
for W in [100000,1000000,100000000,1000000000]:
 alpha=log2(3);h=floor(log(W/(100*log(W)),3))
 walls=sorted([0,1]+[ceil(alpha*j)-alpha*j for j in range(1,h+1)])
 l,u=max(zip(walls,walls[1:]),key=lambda z:z[1]-z[0])
 phi=(l+u)/2
 L=ceil(W*2**(l+(u-l)/4));U=floor(W*2**(u-(u-l)/4))
 B=[floor(phi+alpha*j) for j in range(h+1)]
 E=B[h];M=1<<(E+1);inv=pow(3**h,-1,M)
 count=[0]*(h+1)
 def dfs(j,i,es,sheets,C,ee):
  if j==h:
   if i:return
   t=((1<<E)-C)*inv%M;x=L+(t-L)%M
   assert x<=U and x%2
   y=x
   for k,(e,I) in enumerate(zip(es,sheets)):
    v=3*y+1;assert v%(1<<e)==0 and (v>>e)%2
    y=v>>e;assert W<<I<=y<W<<(I+1)
   count[sum(I>0 for I in sheets)]+=1
   return
  d=B[j+1]-B[j]
  for ni in range(i+d):
   e=i+d-ni
   dfs(j+1,ni,es+[e],sheets+[ni],3*C+(1<<ee),ee+e)
 dfs(0,0,[],[],0,0);total+=sum(count)
assert total==2861
```

## Archive interpretation

The [signed-germ physical alias separation](https://github.com/eliottcassidy2000/each-problem/commit/4de5f550376a7a9be867b329cc7dff3ccf7888e6) is an extra compatibility condition along high trajectories at longer returns. This note gives the contrasting limitation at the *critical local window*: every final-low symbolic history already lifts and automatically obeys all universal physical constraints. The [all-width band diffusion](https://github.com/eliottcassidy2000/math/commit/a38689e5fe50d1de1bbec6f224dde7f3ec2a9402) used killed-walk confinement; here a reflected queue controls the modulus charge uniformly even for unlimited excursions. The [marked CRT tail saturation](https://github.com/eliottcassidy2000/math/blob/6a7261d6d5fc2798e5f72abf2bb1675a8cb8c038/01-canon/theorems/THM-2060-crt-tail-coset-saturation.md) distinguishes one residue supply from a common phase intersection; here a single macroscopic-enough buffered cell certifies the conjunction. Further cycle progress must impose global cyclic compatibility, longer cross-window relations, or improve the period-size arithmetic, not merely refine the same local occupation counting exponent.
