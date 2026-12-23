# Exact all-zero margin threshold on every intermediate short side

**Theorem.** Fix integer m>=3 and 1<=s<m, u=m+s. For each column require its weight to be zero modulo m; prescribe arbitrary named row residues r_i modulo m with sum zero modulo m. Define Amax=m+s-2. The least universal width b is the first integer b>=Amax satisfying the applicable test:
* If b<=2m-2, put k=b-m+1. Require
  k*u-k(k+1)/2+(m-1-k) > m(m-2).
* If b>=2m-2, require
  b >= m+floor(m(m-3)/(2s)).
The tests agree at their common endpoint. All larger widths work (append zero columns). This closes the zero-column sector on every intermediate shore, beyond the [full first-short-side theorem](https://github.com/eliottcassidy2000/math/commit/7c734d4f90f7bb1a429a0ae9bc0e1e0fac6c0f3b). It is a lower bound for unrestricted column residues, not their full classification.

## Proof
Every column is empty or has exactly m ones. If t columns are active, row weights d_i must be in [0,t], congruent to r_i and sum mt. Conversely these conditions suffice by Gale-Ryser: for i<=m each top-i sum <=it, and for i>=m it is <=mt, which are precisely the capacities of t equal-weight m columns. Set a=sum r_i/m (integer), L=max(a,max r_i) and S(t)=sum_i [t-r_i]_m, using least nonnegative residues. Existence at t iff t>=L and S(t)<=s*t. Indeed the largest permitted row weights total u*t-S(t); their minimum totals ma. All intermediate multiples of m are attained by distributing m-increments. The bound Amax=floor(u(m-1)/m)=u-2 is attained by filling residues m-1 then reducing by the required small remainder to a multiple of m. Therefore b>=Amax is necessary. If a>=m-1 then t=a suffices because all r_i<=a and raw degrees sum mt.

### Short-window regime: b between m-1 and 2m-2
If a<m-1, all t>=m-1 have t>=L. Let t=m-1+j (0<=j<=k), and n_i=count(r=i). Directly,
  (S(t)-s*t)/m = m-1-a+j - sum_{i<j} n_i.
If no t in this window works then N_i=sum_{l<=i} n_l <= m-1-a+i for i=0,..,k-1. Moreover no t=a works, so max r_i>=a+1. (If max r_i<=a, t=a gives the raw row degrees.) Hence by layer counting
  ma = sum r_i >= k*u - sum_{i=0}^{k-1} N_i + max(0,a+1-k)
     >= k*u - k(m-1-a) - k(k-1)/2 + max(0,a+1-k).
The difference of the left side and final bound is nondecreasing in a for k<=m-1: increasing a by one gains m-k and costs at most one from the max term. Thus the largest possible slack occurs at a=m-2, where the right side becomes Q=k*u-k(k+1)/2+(m-1-k). If Q>m(m-2), no failure is possible.

For necessity if Q<=m(m-2), take a=m-2: choose one copy each of 0,...,k-1, all other u-k entries at k, and raise one of those to m-1 (no change when k=m-1). Total Q, all prefixes N_i<=i+1. Increase remaining entries individually until total m(m-2); this is always possible because the total available maximum u(m-1) is larger, and increments never increase any N_i. The resulting histogram has max residue m-1, so t<m-1 impossible. It has a=m-2, so the formula above gives S(t)-st>=m for every t in the window. This constructs an actual compatible bad margin for each b with Q<=m(m-2).

### Full-window regime: b>=2m-2
All t in [b-m+1,b] now >=m-1. For a<m-1 the lower row limit always holds. Write D_t=(S(t)-s*t)/m, integers. On a full cycle their sum is
  H=m(m-1)/2 + s(m-1)-s*b.
If H<m, not all D_t can be positive, so one t works. For a>=m-1 use the earlier t=a. The inequality H<m is exactly the stated b>=m+floor(m(m-3)/(2s)).

For the reverse when H>=m, prescribe m positive integers x_t of sum H in nonincreasing order, differing by at most one. Extend x_{t+m}=x_t-s. Define the row histogram by n_{(t+1) mod m}=1-(x_{t+1}-x_t), including the wrap (this is a histogram in the row residue r, not in the omission residue). All n are nonnegative since every increase is <=1, including the wrap; their sum is m+s. For the actual S(t) the increment of D_t is 1 minus that same count, since [t-r]_m wraps when r=t+1 mod m. Also its full-window sum is H, independent of row histogram, whether D is integer or rational. Consequently D_t=x_t by equal increments and equal sum, which additionally proves row compatibility. Positivity persists backwards (earlier cycles add s), so no t<=b can work even without the row-box constraint. This gives actual bad named margins.

## Checks and synthesis
Exact histogram census by enumerating all weak compositions of u into m counts, restricting sum of residue labels modulo m, and testing row-degree feasibility confirms every (m,s) for 3<=m<=9, 1<=s<m. Threshold rows by m:
3: 3,3
4: 6,5,5
5: 10,7,7,7
6: 15,10,9,8,9
7: 21,14,11,10,10,11
8: 28,18,14,13,12,12,13
9: 36,22,18,15,14,14,14,15.

An exact proof connects three old structures rather than merely matching constants:
* [Ordered path-union Ferrers capacity](https://github.com/eliottcassidy2000/math/commit/05f9e577449c6edfe82773d490541bf46b55c931): layer counting by actual prefix capacity gives the quadratic truncated staircase, here with one mandatory top mark.
* [Marked Bott balanced-block deletion](https://github.com/eliottcassidy2000/math/commit/72989bdba148eb4688f72f8330353584cc9c123e): one named odd defect survives the balanced quotient; here max r>a is exactly the marked top needed to prevent an earlier realization.
* [Fixed-offset Pell routing lanes](https://github.com/eliottcassidy2000/math/commit/233700a10d485e10a007c3f15e15c5c336401a5e): the full-cycle obstruction has a prescribed drift s, and the actual histogram is recovered from integer increments rather than just the aggregate mean. This is an analogy of phase/routing proofs, not a Pell identity.

The main new split is between a short clipped Ferrers obstruction and a full rotating mean obstruction. At s=1 the full branch recovers the triangular threshold. At m=6,s=4 it yields 8, but at s=5 the mandatory row budget gives 9. Asymmetric named information can therefore exhibit a nonmonotone frontier. The unrestricted mixed-column problem at intermediate shores remains open.
