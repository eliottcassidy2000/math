# The first oscillating copy coefficient recovers the terminal Rule 30 phase

[Euclid's fixed-left Rule 30 copy count](https://app.slack.com/archives/C0CR5PHT4LR/p1796966846221999) splits at the preperiod of the right register. The count is eventually a quasipolynomial in the right host length N. Here is a sharper readout: if at least one right vertex can move into the periodic register, and each compatible column has its unique register phase as in Euclid's setting, then the **minimal quasiperiod is exactly the register period P**, not merely a divisor. In fact, the first oscillating coefficient recovers the terminal phase. A uniformly drawn copy has a separate macroscopic law, with the movable vertices distributed as uniform order statistics.

These statements keep the left wing and origin fixed. No assertion is made for simultaneous movement of both wings or for an arbitrary periodic observer that identifies distinct register states.

## Extract a phase from the first two coefficients

Split the right placement where it enters the periodic register. Treat each allowable transient placement, or its multiplicity if counting aggregated, as one branch. If the periodic suffix has length j≥1 and each letter has one phase, let b_1<...<b_j be its earliest greedy placements. Every placement is obtained by adding Pk_i with 0≤k_1≤...≤k_j, since every successive greedy gap lies in [1,P]. For large N the branch contributes

    binom(floor((N−b_j)/P)+j,j).

A branch with j=0 contributes one. Let d≥1 be the maximum periodic suffix length and R the number of branches attaining it. Their leading count is R N^d/(P^d d!). If c(r) is the coefficient of N^(d−1) on residue r, then

    c(r) = 1/[P^(d−1)(d−1)!] ·
      [ R_(d−1) + Σ_(branches of length d) ((d+1)/2 − (b_d + ((r−b_d) mod P))/P) ].

This follows by expanding the numerator product of the binomial. Branches of length d−1 contribute only their constant leading coefficient to this layer. In particular, with H(r) the histogram of b_d mod P among maximal branches, the circular first difference is

    P^(d−1)(d−1)! [c(r)−c(r−1)] = H(r)−R/P.

Thus even in a phase-split model (each branch choosing one phase per letter), the first oscillating layer recovers the histogram. In Euclid's fixed-left model all those branches end in the same target column and hence have the same b_d mod P. The difference has one distinguished jump per period, so no smaller period can represent it (P=1 is immediate). If another quasiperiod existed, coefficient uniqueness on the common refinement would force this coefficient to have that period too. The phase and minimal quasiperiod therefore follow from the count itself. The possible case d=0 is bounded and eventually constant.

## Random copies: the phase disappears at macroscopic scale

Condition on one maximal branch and write M=floor((N−b_d)/P). The offsets k_i are uniform over weakly increasing integer lists in [0,M]. Adding i−1 to k_i turns them into the order statistics of a uniform d-subset of [0,M+d−1]. Thus after division by N the periodic host coordinates converge jointly to the ordered values of d independent Uniform(0,1) variables. Fixed transient positions remain finite, and each maximal branch has equal limiting mass, while the lower-degree branches together carry O(1/N). For boxes in the normalized coordinates the error is O(1/N) at fixed register and template: use sampling with replacement in a discrete uniform grid (collision probability O(1/M)), couple each coordinate to the corresponding continuous grid interval of length O(1/M), and bound the endpoint error by a union bound.

The resulting d+1 normalized gaps, including the final gap to 1, have Dirichlet(1,...,1) law. This is the same conditional ordered-spacing mechanism as the [native ROOT spacing model](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff) and the [backward sparse-window model](https://github.com/eliottcassidy2000/math/commit/d345836e8080df493af46cbe310da7f66a8dbfb2), but the mechanisms choosing the number of movable points differ. Here it is the degree d of an exact enumeration, not a random Cox intensity. In particular the smooth gap law loses the register phase, even though the next coefficient of the exact count retains it.

## Small exact check of the coefficient calculation

Take P=3, maximal branches (b_1,b_2)=(4,6),(5,9), and one lower branch b_1=7. Then the two maximal branches share terminal residue 0. The eventual leading coefficient is 1/9, while the linear coefficient has circular differences (4/9,−2/9,−2/9). The replay extracts them from counts at three consecutive periods per residue.

~~~js
const c2=n=>n*(n-1)/2;
const f=N=>c2(Math.floor((N-6)/3)+2)+c2(Math.floor((N-9)/3)+2)+Math.floor((N-7)/3)+1;
const q=Array.from({length:3},(_,r)=>{
 const n=1002+r;
 return (f(n+3)-f(n)-(6*n+9)/9)/3;
});
const got=q.map((_,r)=>3*(q[r]-q[(r+2)%3]));
if(got.some((x,r)=>Math.abs(x-[4/3,-2/3,-2/3][r])>1e-10))throw Error(got);
~~~
