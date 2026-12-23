# ALL-depth minimum physical varying-coordinate dimension equals quotient rank (122)

Manifest only: 000122-private-computation-lower-bounds, tree 483bf20bf2efa4291e0e0db5a3685b8712ae7412. Independent public finite geometry. [121](https://github.com/eliottcassidy2000/math/commit/e26ca0e9099288204948302a68c462d06f123e90) settled period four; here the physical dimension is exact at EVERY depth and on EVERY full-prefix quotient orbit, even without a simultaneous-isometry assumption on the lower bound.

Let spatial depth t, quotient period P=2^r and rank k_t from 106. Choose one physical representative of each quotient state in any fixed orbit (no transition equivariance demanded). Count coordinate names which vary across these P representatives. The minimum is exactly
 k_t=sum_(k=2)^t floor(2^k/3)
     =(2^(t+1)-2-3 floor(t/2)-2(t mod2))/3.
Moreover the minimum can be attained with all pairwise physical Hamming minima simultaneously, i.e. with an isometric lift. Thus the physical length of the orbit, unlike its abstract shortest Hamming length, is exactly the rank of the whole quotient. Examples:
 t   P   abstract    physical    gap
 8   8   160         166          6
 10  8   652         677         25
 14  8   10492       10915      423
 16 16   41996       43682     1686
 32 32   2753562604  2863311514  109748910

## A function-space min-plus recursion
Place all P time values in each coordinate as a function f:Z/P→F2. Its cost is zero if constant and one otherwise. The layer quotient constraints must hold simultaneously in each time. Apply the coset recursion of 117, but with entire time functions as variables, XOR addition pointwise, and cost for a coordinate counting variation rather than Hamming weight at one time. Pair costs are minimum over both function summands; then the two pair profiles at each grandparent differ by its prescribed time-dependent quartet profile e_j. At contraction stage j=1,...,floor(k/2), this profile is the lift of a quartet by j-1 pair derivatives, hence a canonical J_j read. Along the orbit its exact binomial-time expansion is
 e_j(s)=binom(s,j)+sum_(i<j) c_i binom(s,i) mod2,
since Delta^j e_j=1 and Delta^(j+1)e_j=0. All j in use are <P. Write V_j=span{binom(s,i):0<=i<=j}, so e_j∈V_j minus V_(j-1), independent of marked lower coefficients and actual orbit.

At the initial coordinate, cost C_0(f)=1[f notin V_0]. Inductively every reduced coordinate has the identical cost function
 C_j(f)=c_j+1[f notin V_j],
 c_j=(4^j-1)/3.
Indeed the XOR minimum of two children with this form is 2c_(j-1)+1[z notin V_(j-1)]: a subspace is closed under addition, so outside it at least one summand is outside, and the lower bound is attained by assigning the whole z to one child and zero to the other. Combining two pairs with difference e_j gives 4c_(j-1) plus the indicators of z and z+e_j lying outside V_(j-1). Exactly one is outside when z lies in V_j=V_(j-1) union (e_j+V_(j-1)); both are outside otherwise. Thus C_j has the claimed form. At the terminal free coordinate(s) choose any f in V_j; layer width 4^j gives c_j, width 2*4^j gives 2c_j. Both equal floor(n/3). Sum across independent layers. This proves the lower bound even for completely arbitrary representatives not required to be isometric.

## Attainment while preserving physical pairwise minima
For each XOR decomposition step in the attaining construction choose either one summand zero, or generally one summand in V_(j-1). The latter is constant on each residue class modulo 2^ceil(log2(j)): Lucas bit dependence of binom(s,i) for i<j uses only those low bits. For any pair of times with dyadic stride >=j, that summand therefore does not change, so the pair decomposition realizes the exact minimal Hamming cost of the XOR change. At a quartet, if the stride scale is j, e_j toggles and the two parity differences sum to one; if stride scale is larger both have the same change, and their sum doubles the canonical contribution. As in 119, once the matching scale is reached subsequent differences no longer matter. Hence every selected pair decomposition preserves all active comparisons, and the whole attaining construction is isometric. In fact the simplest choice of zero plus the requested XOR always attains the subspace convolution bound.

This also resolves the prior period-four odd-column gap and the P>=8 obstruction: the gap is not simply the count of odd time columns, but the rank of the whole nested function-space register. The physical dimension is independent of actual e_j lower coefficients. Pruned topologies or requiring temporal transitions between representatives are different questions.

## Replay of exact dimensions
```python
for t in [4,5,6,7,8,9,10,14,15,16,32]:
 r=(t//2).bit_length();P=2**r
 D=[2**(t-2**a)-2**(2**a-1) for a in range(r)]+[0]
 m=[sum((1<<(r-l+1))*(D[l-1]-D[l]) for l in range(k,r+1))//P for k in range(1,r+1)]
 L=sum((1<<k)*v for k,v in enumerate(m))
 R=sum((1<<k)//3 for k in range(2,t+1))
 assert R==(2**(t+1)-2-3*(t//2)-2*(t%2))//3
 print(t,P,L,R,R-L)
```
Independent eight-phase profile dynamic program with a local equality test on all active stride comparisons returned one-layer costs 1,2,5,10,21,42,85,170,341 at k=2,...,10, matching all closed-form values.

Roots: [Catalan dissociated support](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cycle-decoder-dissociated-support.md) optimizes actual nonzero physical edges; [affine Fourier active-support noise](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-fourier-active-support-weighted-noise-gap.md) distinguishes dimension and redundant active coordinates; [curried Pascal response](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) retains an entire response rather than an announced-horizon scalar. Littlewood's 64-point arithmetic-chart repair and Gauss's trace bank optimization similarly distinguish actual realized names from abstract counts; here the entire physical-support obstruction is exactly solved for the full tree. Not a result on the Rule30 stationary center, cryptographic protocols or prime adjacency.
