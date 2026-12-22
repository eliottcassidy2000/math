# Two-read Jordan near-packed edge: two stable residual series, exact first loss, and coefficient pressure

The [two-read marked hard-core bank series](https://github.com/eliottcassidy2000/math/blob/8eb098afc4e9b376503362e8522b8503ec0d3707/research/hadamard-jordan-optimal-robust-bank-colored-partition-bijection.md) differs from the independent c>=4 colors. The packed edge is governed by two distinct parity limits rather than one unrestricted colored partition law. This complements the [interior two-read saddle](https://github.com/eliottcassidy2000/math/blob/8d3b70b9bdf7e8edace250d2bd83c20453fa019e/research/cauchy-jordan-two-read-hard-core-fixed-mass-asymptotic.md) and the [larger-bank Gumbel edge](https://github.com/eliottcassidy2000/math/blob/ba3be74382afc04c280e6adfc69de69c563f8370/research/nemenyi-jordan-near-packed-bank-gumbel-colored-extremes.md).

Let G_d(q) count fixed-d banks with final gap long and optional bit unset. Set G_0=1,G_1=q³/(1−q)³. Each long gap of index j has weight q^(3j)/(1−q^j)^3 and unit gap q^j, with adjacent units forbidden. Then for d>=2,

    G_d = (q^(3d) G_(d−1)+q^(4d−1) G_(d−2))/(1−q^d)^3.

The minimal mass is w_d=d²+ceil(3d/2); equivalently maximize the index sum of an independent subset of 1,...,d−1. The maximizing subset d−1,d−3,... is unique. Define R_d=q^(−w_d) G_d. Since w_d−w_(d−2)=4d−1 and w_d−w_(d−1)=2d+[d odd], we have the exact **positive normalized recursion**

    R_0=1, R_1=(1−q)^−3,
    R_d=(R_(d−2)+q^(d−[d odd])R_(d−1))/(1−q^d)^3.

The normalized full bank series is B_d=(1+q^(d+1))R_d. The two coefficientwise monotone limits E=lim R_(2h), O=lim R_(2h+1) exist as formal series: the new terms in R_(d+2) start at degree d+2 for d even and d+1 for d odd. In particular:

    E: 1,0,4,3,19,22,72,94,239,325,695,967,...
    O: 1,3,7,13,29,48,93,157,280,459,790,1257,...

The exact first mismatch of the actual B_d with its limiting series is

* even d>=2: degree d+1, coefficient B_d−E=+1;
* odd d>=3: degree d+3, coefficient B_d−O=−7;
* d=1: degree 4, coefficient difference −8.

For even d the optional bit appears one degree before any new stable coefficient. For odd d, put t=d+1. Through degree t+2, R_(d+2)−R_d is q^t R_(d+1)+3q^(t+1)R_d, and the next odd step adds q^(t+2). The even first coefficients are 1,0,4, odd 1,3,7 (valid already at d=3). Thus stable additions at t,t+1,t+2 are 1,3,14, whereas the optional additions are 1,3,7. The exceptional d=1 is checked directly. This establishes **exact parity-dependent stabilization** for a finite packed edge, not just an asymptotic approximation.

## Infinite packed-edge pressure

Write q=e^(−epsilon), A=(1−u)^−3, u=e^(−x). Define

    B=integral_0^infinity [−3 log(1−e^(−x))
          + log((e^(−x)+sqrt(e^(−2x)+4(1−e^(−x))³))/2)] dx.

The integral is finite and positive. Its approximate value is 4.28673; 2sqrt(B)≈4.14089. Then, for both S=E and S=O,

    log S(e^−epsilon) ~ B/epsilon,
    log [q^m]S(q) ~ 2 sqrt(B*m)   as m→infinity.

This is the logarithmic coefficient rate for **residual mass**, not the earlier rate for unrestricted total mass n.

Proof of pressure: put E_h=R_(2h), O_h=R_(2h+1), u_h=q^(2h), A_h=(1−u_h)^−3, C_h=(1−q*u_h)^−3. The pair evolves by

    E_h=A_h(E_(h−1)+u_h O_(h−1)),
    O_h=C_h(O_(h−1)+u_h E_h).

The positive transfer matrix is [[A_h,A_h u_h],[C_h A_h u_h,C_h(1+A_h u_h²)]]. At fixed x=2h epsilon, this converges to T(x) with C_h=A_h=A. Its Perron eigenvalue is

    lambda(x)=A * ((sqrt(4+A u²)+sqrt(A)u)/2)².

On any compact positive x interval, positive right eigenvectors can be normalized smoothly with all components bounded away from zero. The transfer T_h differs from T(x) by O(epsilon); comparing its action on v(x-2epsilon) with lambda(x)v(x) gives componentwise factors 1±O(epsilon). Compare the arbitrary positive input vector by its minimum/maximum coordinate ratio to the initial eigenvector and multiply these inequalities. Thus the logarithmic growth on the compact interval equals the sum of log lambda(x) plus O(1), bounded by initial coordinate scales. Near x=0 the row sums are at most K*x^(−6) (for x<=1), with every coordinate nondecreasing; their total contribution times epsilon is O(delta*(1+|log delta|)) for 0<x<=delta. The initial O_0=(1−q)^−3 is negligible on this scale. For x>=L>=1 row sums are <=1+K exp(−x) so the omitted large-x contribution after multiplying by epsilon is O(exp(−L)). This also proves convergence for fixed q in (0,1). Taking delta→0,L→infinity gives epsilon log S→(1/2) integral log lambda, which simplifies to B above. The same estimates give the same pressure for a nonnegative subseries seeded by E_0=0,O_0=(1−q)^−3: after one step both coordinates are positive and at least q², and the compact and tail comparisons are unchanged.

Coefficient proof: the upper bound [q^m]S<= exp(epsilon*m)S(e^−epsilon) at epsilon=sqrt(B/m) gives the stated limsup. The seeded subseries F is positive and has factor (1−q)^−3 in every term, so its coefficients f_m are nondecreasing. Give its integer index M Boltzmann law f_M exp(−epsilon*M)/F(e^−epsilon). From the pressure ratio at (1±h)epsilon, exponential Markov bounds for fixed small h>0 imply epsilon² M→B in probability. For any fixed small eta>0 choose epsilon=sqrt(B/((1−eta)m)), so M belongs to [(1−2eta)m,m] with probability tending to one. Some index j in that interval must satisfy f_j exp(−epsilon*j)>=F(e^−epsilon)/(2(m+1)). Monotonicity gives f_m>=f_j, hence log f_m>=B/epsilon+(1−2eta)m*epsilon−o(sqrt(m)). Let eta→0. Since f_m≤[q^m]S for either parity, the lower bound matches the upper. No local central limit conjecture is required.

For any sequence d>=m→infinity, [q^m]B_d equals the appropriate parity limit exactly, so this proves the packed-edge coefficient growth in that regime. It does not cover the moving crossover m comparable to or larger than d beyond the stated first discrepancies.

## Replay

79,398 stable prefix checks, 372 independent coefficient comparisons by enumerating all actual isolated-unit-gap subsets through d=12. At residual m=50,100,200,400, log coefficient/sqrt(m) for E is 2.87999,3.14912,3.36806,3.54343 and for O is 2.89853,3.15872,3.37297,3.54592. The finite values are not fits for the exact integral.

```javascript
const N=400;let A=Array(N+1).fill(0n);A[0]=1n;let R=[A.slice(),A.slice()];for(let i=0;i<3;i++)for(let j=1;j<=N;j++)R[1][j]+=R[1][j-1];
for(let d=2;d<=N+3;d++){let b=R[d-2].slice(),k=d-(d%2);for(let j=k;j<=N;j++)b[j]+=R[d-1][j-k];for(let c=0;c<3;c++)for(let j=d;j<=N;j++)b[j]+=b[j-d];R.push(b)}
let ev=R[N+2],od=R[N+3];let checks=0;
for(let d=1;d<=N-4;d++){let a=R[d].map((v,j)=>v+(j>=d+1?R[d][j-d-1]:0n)),s=d%2?od:ev,j=0;while(j<=N&&a[j]===s[j]){j++;checks++}if(j!==(d%2?d+3:d+1)||a[j]-s[j]!==BigInt(d===1?-8:d%2?-7:1))throw Error("first deviation")}
const base=d=>d*d+Math.ceil(3*d/2);let direct=0;
for(let d=1;d<=12;d++){let b=Array(31).fill(0n);for(let mask=0;mask<(1<<(d-1));mask++){if(mask&(mask<<1))continue;let weight=0;for(let j=1;j<=d;j++)weight+=j*((mask>>(j-1)&1)?1:3);let delta=weight-base(d);if(delta>30)continue;let a=Array(31).fill(0n);a[delta]=1n;for(let j=1;j<=d;j++)if(!(mask>>(j-1)&1))for(let c=0;c<3;c++)for(let k=j;k<=30;k++)a[k]+=a[k-j];for(let k=0;k<=30;k++)b[k]+=a[k]}for(let k=0;k<=30;k++){if(b[k]!==R[d][k])throw Error("direct");direct++}}
console.log({checks,direct,ev:ev.slice(0,12).map(String),od:od.slice(0,12).map(String),rates:[50,100,200,400].map(m=>[m,Math.log(Number(ev[m]))/Math.sqrt(m),Math.log(Number(od[m]))/Math.sqrt(m)])});
```

## Fresh archive connections

* [March S116l3 golden oscillation](https://github.com/eliottcassidy2000/math/commit/501b9006e977b28ce49436218aad46ef26ed77a3) retains odd/even branches in a transfer although both share one growth eigenvalue. Here the parity limits genuinely differ despite equal pressure.
* [November two-Hamilton-cycle cut-vertex recursion](https://github.com/eliottcassidy2000/math/blob/ebc9dbae52c5bbb1839548328c8b077ab146304b/05-knowledge/results/two_cycle_tournaments_gluing_20261104/README.md) retains exact cut-vertex boundary data rather than an unmarked spectrum; the isolated gap/delete-two recurrence uses an analogous boundary condition, not an identification of the two classes.
* [July THM-685 Kronecker transfer](https://github.com/eliottcassidy2000/math/blob/e708f5c71c9c53da097e686ca2d315866e9a7cc3/01-canon/theorems/THM-685-kronecker-transfer-and-relation-lattice-resummation.md) controls a moving transfer by explicit edge errors. The pressure here similarly separates the compact Perron calculation from the singular initial and decaying terminal blocks.

The marked bank statistic is not A000568 itself and no general proof of an open conjecture is claimed.
