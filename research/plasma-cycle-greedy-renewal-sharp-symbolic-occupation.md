# Greedy low-start renewal reaches the sharp symbolic occupation threshold for Collatz cycles

26 December 2026. Improving the [cyclic autocorrelation bound](https://github.com/eliottcassidy2000/math/commit/6a7261d6d5fc2798e5f72abf2bb1675a8cb8c038), we remove the loss from conditioning the window's first vertex to be low. We also prove that the occupation entropy used in this argument is exactly sharp for symbolic mechanical sheet histories (even when the final vertex must be low). Physical realizability is still a separate question.

**Theorem.** Every sufficiently large-minimum genuine positive Collatz cycle has strictly more than 6.648% of its odd vertices at least twice its minimum. More precisely the limiting universal lower density is at least the unique positive root epsilon_* of

    (beta+epsilon) ln(beta+epsilon) - beta ln beta - epsilon ln epsilon = ln(3)/5.117,
    beta=log_2(3)-1.

Numerically epsilon_*=.0664825542..., with the same safe published linear-form exponent as before. There is no bound on the maximum excursion height.

## 1. Deterministic low-start selection, with no mixing assumption

Take any cyclic binary word of length r, density delta of ones, and window length h<r. Let B count all starts i with x_i=0 and at most floor(epsilon h) ones at the following h positions. Set A=floor(epsilon h)+1, with 0<epsilon<1.

Cut the cycle at any fixed site. Read the resulting linear word left to right. At a one, take a singleton. At a zero, take the next h+1 positions as a block if they fit. Stop if a full zero-start block no longer fits, leaving at most h sites. Every complete zero-start block whose start is not counted by B contains at least A ones. Each bad block consumes h+1 sites, and there are at most B of them. Each singleton has density one. Therefore

    r delta >= [A/(h+1)] [r-h-(h+1)B].

This is an exact inequality even if the bracket is negative. In particular, when r/h grows, h grows, and delta<=epsilon-eta for any fixed eta>0, B>=c_eta r/h. Only a polylogarithmic fraction of distinct low starts is needed in the physical counting argument. A constant fraction is unnecessary. This improvement comes from disjoint variable-length renewal blocks, not a claim that cyclic autocorrelations are greater than the previously proved bound.

For a cycle with odd minimum W, use h=floor(log_3(W/(10 ln W))) and mark x_i=1 precisely for odd state >=2W. The [physical fugacity bound](https://github.com/eliottcassidy2000/each-problem/commit/0698bd4567b60008f192be1cbc4ff634128e3003) counts at most W^(s+o(1)) distinct low starts whose next h destinations contain at most epsilon h high sites, where for any fixed 0<z<1/8,

    s=[-beta ln(1-z)-epsilon ln z]/ln 3.

This uses positive unbounded excursions, counts words with a terminal factor 2^(sheet height), and gives each corrected mechanical phase its own residue interval. It does not assert that all symbolic paths lift to integers. The [Bondareva–Luchin–Salikhov 2018 theorem 1](https://doi.org/10.22405/2226-8383-2018-19-1-15-25) with safe exponent 4.117 gives r >= c W^(1/5.117), as derived in the previous note from the exact positive cycle logarithmic identity. Thus r/h goes to infinity. If delta<=epsilon-eta and s<1/5.117, the disjoint-block lower bound B>=c_eta r/h contradicts the physical upper power. Minimize s at z=epsilon/(beta+epsilon), which is below 1/8 near the displayed root. Let epsilon increase to epsilon_* to get the asymptotic lower density statement.

For the explicit 6.648% claim choose epsilon=33241/500000=.066482, z=51027/500000=.102054, and delta<=.06648. All constants are rational. The log certificate below gives an upper numerator 214698054980/10^12 and lower ln3=1098612288662/10^12, so 5117 times the former is strictly less than 1000 times the latter. This proves the claimed strict bound for sufficiently large W (not an effective numerical cutoff).

## 2. The symbolic entropy is sharp, including final-low requirement

Consider *any* d-vector in {1,2}^h with b twos, b/h -> beta in (0,1). Write a_j=d_j-1. For paths i_0=0, 0<=i_j<=i_(j-1)+a_j let K count positive destinations. Let Z_h(z)=sum z^K over paths also ending at i_h=0. The exact common eigenfunction R^i, R=1/(1-z), gives a Doob-normalized Markov transition.

Specifically, let G_j be independent geometric waiting counts with P(G_j=k)=z(1-z)^k for k>=0. Then

    X_j=max(0,X_(j-1)+a_j-G_j), X_0=0

has transition probability z^[i_j>0] R^(i_j-i_(j-1)-a_j) on every allowed move. For i_j>0 this is exactly the point mass at the required G; for i_j=0 it is the full geometric tail. Products telescope, so

    Z_h(z) = R^b P(X_h=0).

This is an exact symbolic change of measure, unrelated to any independence assumption about actual odd Collatz valuations.

For 0<z<1/2, the all-one increment comparator Y_j=max(0,Y_(j-1)+1-G_j) has stationary geometric law P(Y=i)=(1-q)q^i, q=z/(1-z). Indeed for j>=1 its output mass is (1-q)q^(j-1) z/[1-q(1-z)] = (1-q)q^j; normalization gives the zero mass. Couple X with a stationary Y using the very same G_j. Since X_0=0<=Y_0 and every a_j<=1, X_j<=Y_j for all j. Consequently

    (1-2z)/(1-z) <= P(X_h=0) <= 1,

uniformly in h and the whole mechanical word. In particular log Z_h(z)/h -> -beta ln(1-z). This is much stronger than the eigenfunction upper bound alone: it gives the exact exponential rate for endpoints at zero, with a uniform bounded multiplicative loss.

Under the probability measure on final-low histories proportional to z^K, the mgf of K is Z_h(ze^t)/Z_h(z). For t in a fixed small two-sided neighborhood of zero this proves exponential concentration of K/h about k(z)=beta z/(1-z): use Chernoff on either side and differentiate the limiting log mgf at zero. More explicitly the limiting log mgf per step is beta ln[(1-z)/(1-ze^t)], differentiable at t=0. For each fixed eta>0 the fraction with |K/h-k(z)|>eta decays exponentially, uniformly over b=beta h+O(1).

Fix 0<epsilon<beta. For the upper bound, use Z_h(z) z^(-epsilon h) with z=epsilon/(beta+epsilon)<1/2. For the lower bound choose e<epsilon, z_e=e/(beta+e), and a small band [e-eta,e+eta] inside (0,epsilon). By concentration its total tilted probability tends to one, so its number of distinct final-low words is at least (1-o(1)) Z_h(z_e) z_e^(-(e-eta)h). Send eta to zero and e upward to epsilon. We obtain the sharp symbolic entropy

    lim (1/h) ln #{legal paths with i_0=i_h=0, K<=epsilon h}
       = (beta+epsilon) ln(beta+epsilon)-beta ln beta-epsilon ln epsilon.

This holds for every choice of input word with the stated limiting b/h, not just one rotation phase. Since the physical count has an upper correction for arbitrary final heights, this sharpness applies to the combinatorial occupation envelope, not actual seed counts. Sharper Diophantine input or physical compatibility between the named residue and phase interval could improve the population threshold; refining the same symbolic occupation fugacity alone cannot lower the final-low symbolic exponent.

## 3. Exact replay

The cyclic packing inequality was checked in 540684 cases (all binary words with lengths 2 through 13, all 1<=h<r, epsilon=1/15,1/3,2/3). The uniform partition comparison was verified with exact integers for 24573 cases (every binary increment word through length 12, z=1/10,1/4,2/5). The proofs above do not depend on these finite computations.

```python
from fractions import Fraction as F
S=10**12
def ceil(a,b): return (a+b-1)//b
def lg(p,q,J,up):
 a,b=p-q,p+q
 v=0
 for j in range(J):
  k=2*j+1;n=2*S*a**k;d=k*b**k
  v+=ceil(n,d) if up else n//d
 if up:
  k=2*J+1;v+=ceil(2*S*a**k*b*b,k*b**k*(b*b-a*a))
 return v
assert 2**158496<3**100000<2**158497
a,b,c=lg(500000,448973,20,True),lg(500000,51027,100,True),lg(3,1,30,False)
u=ceil(58497*a,100000)+ceil(33241*b,500000)
assert (a,b,c,u)==(107645346137,2282253194093,1098612288662,214698054980)
assert 1000*c-5117*u==2341329340>0
checks=0
for h in range(13):
 for w in range(1<<h):
  for p,q in [(1,10),(1,4),(2,5)]:
   v=[1];b=0
   for t in range(h):
    a=(w>>t)&1;b+=a;u=[0]*(len(v)+a)
    for i in range(len(v)):
     for j in range(i+a+1):u[j]+=v[i]*(p if j else q)
    v=u
   n=v[0]*(q-p)**b;d=q**(h+b)
   assert n<=d and n*(q-p)>=d*(q-2*p)
   checks+=1
assert checks==24573
cyclic=0
for r in range(2,14):
 for w in range(1<<r):
  x=[(w>>i)&1 for i in range(r)];high=sum(x)
  for h in range(1,r):
   for p,q in [(1,15),(1,3),(2,3)]:
    A=p*h//q+1
    B=sum(not x[i] and sum(x[(i+j)%r] for j in range(1,h+1))<A for i in range(r))
    assert A*(r-h-(h+1)*B)<=high*(h+1)
    cyclic+=1
assert cyclic==540684
```

## 4. Archive connections

The first-eligible greedy packing in [Gilbreath wheel ramps](https://github.com/eliottcassidy2000/math/blob/6a7261d6d5fc2798e5f72abf2bb1675a8cb8c038/research/gilbreath-seven-prime-wheel-greedy-interior-ramp-packing.md) likewise prices distinct failure receipts by disjoint blocks instead of attempting to control all overlapping windows. The [October first-return renewal patch](https://github.com/eliottcassidy2000/math/blob/6a7261d6d5fc2798e5f72abf2bb1675a8cb8c038/05-knowledge/results/collatz_poisson_patch_20261005.md) preserves boundary terms rather than identifying a projected potential with a pointwise cancellation; the new Doob change of measure similarly retains the terminal sheet. The [all-width geometric confinement](https://github.com/eliottcassidy2000/math/commit/a38689e5fe50d1de1bbec6f224dde7f3ec2a9402) has a killed random walk; here the exactly tilted process is reflected and admits a stationary comparator. These are typed proof-method connections, not a solution of ordinary Collatz or Gilbreath.
