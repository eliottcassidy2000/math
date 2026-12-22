# All-order weighted Ferrers local tariff: an effective odd cutoff at 1001 rows

**Theorem.** For every m=2n+1 with n>=500, the reduced minimizing sign/mass profile of the weighted Ferrers functional is uniquely k=n, t=1/2. This bridges the exact finite certificate through 1001 rows in [38c8b965](https://github.com/eliottcassidy2000/math/commit/38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e). With the all-even Fourier theorem [25f24067](https://github.com/eliottcassidy2000/math/commit/25f24067901feb5e9a9530f94207b53e52cf5ebf) and the exact balanced odd/even deletion identity, the **sharp local weighted Ferrers tariff is now proved at every row count**:

    rho_(2n) = rho_(2n+1)
      = [(2n+1) binom(2n,n)-4^n] / [4n binom(2n,n)].

This is the local weighted edit optimization, not the unrestricted Erdős #151 theorem. The finite certificate cited above provides the remaining n<500 cases; I checked its exact recurrence and exclusion thresholds as written, rather than claiming a new independent full finite replay.

## 1. Two-shore exact energy and effective bounds

Write m=2n+1, k<=l, k+l=m, d=n-k, so l=n+d+1 and D=l-k=2d+1. Let a=t/k, b=(1-t)/l, delta=t-1/2, and

    g_j = (4^j/binom(2j,j)-1)/(2j).

Gauss's beta/Bernoulli identity and the exact even-row theorem give

    F = t g_k+(1-t)g_l+E,
    E = integral_0^1 dp/p integral_R (CDF_(a Bin(k,p)) - CDF_(b Bin(l,p)))^2 du.

A minimizer has F<=g_n (the balanced profile value). Jensen gives F>=|2t-1|, so |delta|<=g_n/2. For each p the two CDFs are supported on [0,max(t,1-t)] of length at most 1 and their integral difference has magnitude 2|delta|p. Cauchy-Schwarz, then beta integration, yields **E>=2 delta²**. This is the effective drift bound; no CLT or unspecified big-O coefficient is needed.

Use the Wallis bounds sqrt(pi j)<=R_j<=sqrt(pi(j+1/2)), where R_j=4^j/binom(2j,j). Write D_j=g_j-g_(j+1). Direct subtraction using R_(j+1)=R_j(2j+2)/(2j+1) gives

    D_j = R_j/[2j(2j+1)] - 1/[2j(j+1)],
    D_j-D_(j+1) = 3R_j/[2j(2j+1)(2j+3)] - 1/[j(j+1)(j+2)].

For j>=250 these imply 0<D_j<=.445 j^(-3/2) and D_j-D_(j+1)>=.59 j^(-5/2). Indeed R_j<=1.78 sqrt(j) proves the first upper bound; 3*1.772/[2(2.004)(2.012)]-1/sqrt(250)>.59 proves the second. D_j>0 also for all j>=1, since R_j>=2>(2j+1)/(j+1). All terminating decimals below denote **exact rational constants**.

For n>=500, g_n<=.888/sqrt(n)-1/(2n) and |delta|sqrt(n)<.444, hence t>.480. If k<=n/2 then monotonicity and Wallis give g_k>=1.253/sqrt(n)-1.003/n and g_l>=g_(2n+1)>=.626/sqrt(n)-.25/n. Thus the two-shore base is at least [.480*1.253+.520*.626]/sqrt(n)-1.003/n, strictly greater than g_n for sqrt(n)>=22.36. This excludes k<=n/2.

## 2. Five exact bootstrap steps

Suppose k>=alpha*n, and n^(3/2) E<=B (initial B can be infinite). For n>=500 one has l<=(2.002-alpha)n. Put x=d/sqrt(n), s=|delta|sqrt(n). The even differences above and complementary pairing imply

    (g_k+g_l)/2 - g_n
       >= -.2225/n^(3/2)+ [ .59/(2(2.002-alpha)^(5/2)) ] d²/n^(5/2).

Explicitly pair D_(n-1-j) with D_(n+j) for j=0,...,d-1; their difference contains 2j+1 second differences. Their sum gives d² times the minimum second difference, and the unpaired negative term is -D_(n+d)>=-D_n. Also g_k-g_l <= (2d+1)*.445/(alpha*n)^(3/2). Therefore with U>=.445/alpha^(3/2), L<=.59/[2(2.002-alpha)^(5/2)],

    0 <= n^(3/2) E <= .2225 - L x² + U (2s x + |delta|).

The drift-square bound gives s<=min(.444,sqrt(B/2)/500^(1/4)). An upper bound s0 on s yields constants A>=.2225+U*s0/22.36 and z>=2U s0. Then

    n^(3/2) E <= A+zx-Lx² <= A+z²/(4L).

Its nonnegativity also bounds x by the positive root. The following five rational steps use only these inequalities:

| alpha | B | s0 | U | L | A | z | next alpha | next B |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.5|infinity|.444|1.259|.1066|.2476|1.119|.52|3.19|
|.52|3.19|.268|1.188|.1103|.237|.637|.725|1.16|
|.725|1.16|.162|.722|.1599|.2278|.234|.904|.315|
|.904|.315|.085|.519|.233|.2245|.089|.946|.234|
|.946|.234|.073|.484|.257|.2241|.071|.951|.230|

The next alpha is certified by testing the quadratic at x=(1-next_alpha)*22.36, which is positive and lies strictly above the positive root. (More precisely Lx²-zx-A>0 there.) The exact integer arithmetic replay below verifies all entries by cross multiplication; in particular the last line certifies **k>=.951n, E<=.230 n^(-3/2)** for every n>=500, independent of n.

## 3. The first phase closes the mass and sign windows

The previous bound implies |delta|<=.34 n^(-3/4). Reorder the two shores temporarily if necessary so that a>=b and put eta=a/b-1. The smaller grid spacing satisfies b>=.472/n; also eta<.123, since both counts are between .951n and 1.051n and t is within .34*500^(-3/4)<.00322 of 1/2 (the spacing ratio is at most [.50322/.49678]*[1.051/.951]<1.123).

For the jump of the first binomial CDF at ai, its position between adjacent b-grid points is theta_i={i eta}. The optimal constant level on that interval still incurs square energy of at least b theta_i(1-theta_i) times the squared jump. Its exact beta-weighted squared size is

    J_(k,i)=binom(2i,i)binom(2(k-i),k-i)/[2i binom(2k,k)] >= 1/(4 i^(3/2)).

For the inequality, b_j=binom(2j,j)/4^j decreases, so b_(k-i)/b_k>=1. Also b_i sqrt(i)>=1/2 for i>=1: the sequence increases by squaring its exact successive ratio. Distinct first-shore jumps occupy disjoint second-shore intervals since a>=b. Use i<=floor(1/eta), with all enclosing intervals inside the other grid (in each application below eta n>=4, so i<=n/4 and ai/b<=n/4+1<.951n).

On this first phase theta_i=i eta, so a decreasing-integrand sum gives

    E >= b eta/4 sum_(i<=1/eta) (1-i eta)/sqrt(i)
      >= b sqrt(eta)/4 * (4/3 - 2 sqrt(eta)).

(The integral from 1 to 1/eta has an additional nonnegative term.) If eta*n>=10, the estimate with sqrt(.123)<.351 gives

    n^(3/2) E > .118 * 3.162 * (4/3 - 2*.351) > .235 > .230,

a contradiction. Thus eta*n<10. Now eta<.02 and the same estimate, if eta*n>=4, gives

    n^(3/2) E > .118 * 2 * (4/3 - 2*.142) > .247 > .230,

again impossible. Hence eta<4/n.

Restoring the original shores gives |t-k/m|<=eta/4<1/n (use kr/(l+kr) for the larger spacing ratio r=1+eta). Therefore

    D=|l-k| <= 2m(|delta|+1/n)
      <= 1.362 n^(1/4)+4.004.

This suffices for **exact midpoint pinning**. Pairing complementary prefixes at t=1/2 gives the nonnegative smooth slope at most

    D/sqrt(kl(m-1)) sum_(r=1..n) 1/sqrt(r(m-r))
       <= (pi/2) D/sqrt(kl(m-1)).

Here E|i/k-j/l| is bounded by its hypergeometric standard deviation sqrt[r(m-r)/(kl(m-1))]; the sum is bounded by the integral of a decreasing function over [0,n]. The full-prefix term alone gives a symmetric subgradient kink of radius 2/m. The upper smooth slope divided by that kink is at most

    [pi*2.002/(4*.951)] *
    [(1.362/500^(1/4)+4.004/sqrt(500))/sqrt(2)] < .547 < 1,

using k,l>=.951n. Thus **every optimum has t=1/2 exactly**. No unproved comparison between two competing square-root window constants enters.

## 4. The last sign comparison

At equal masses the ratio eta=(l-k)/k=D/k. Since eta*n<4 and k<=n, the only possibilities are the odd integers D=1 or D=3. If D=3, k=n-1,l=n+2. Then b=1/(2l)>=.498/n, eta=3/(n-1), and sqrt(eta)<.078 for n>=500. The same first-phase inequality gives

    n^(3/2) E > (.498/4)*1.732*(4/3-2*.078) > .253 > .230,

impossible. Thus D=1. The balanced exact odd value and the even formula coincide, as proved by deleting one sample from the larger shore (the two possible resulting means have no minority-grid value strictly between them). The finite complement through 1001 rows and the present n>=500 result cover every odd order. This proves the entire local tariff, not merely eventual balance.

## Integer replay for the five-step bootstrap

Every comparison in the table may be checked without a numerical radical computation. We used the following exact fraction code (no reduction is needed for this small ledger).

```js
const rows=[[".5",null,".444","1.259",".1066",".2476","1.119",".52","3.19"],[".52","3.19",".268","1.188",".1103",".237",".637",".725","1.16"],[".725","1.16",".162",".722",".1599",".2278",".234",".904",".315"],[".904",".315",".085",".519",".233",".2245",".089",".946",".234"],[".946",".234",".073",".484",".257",".2241",".071",".951",".230"]];
function Q(s){let [a,b=""]=String(s).split(".");return [BigInt((a||"0")+b),10n**BigInt(b.length)]}
const mul=(x,y)=>[x[0]*y[0],x[1]*y[1]];
const add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]];
const sub=(x,y)=>add(x,[-y[0],y[1]]);
const div=(x,y)=>[x[0]*y[1],x[1]*y[0]];
const pow=(x,n)=>[x[0]**BigInt(n),x[1]**BigInt(n)];
const gt=(x,y)=>x[0]*y[1]>y[0]*x[1];
const lt=(x,y)=>gt(y,x);
function verify(rows){for(let row of rows){let [a,B,s,U,L,A,z,ap,Bp]=row.map(x=>x===null?null:Q(x));let b=sub(Q("2.002"),a),x=mul(sub(Q(1),ap),Q("22.36"));if(!gt(mul(pow(U,2),pow(a,3)),pow(Q(".445"),2)))throw Error("U");if(!lt(mul(pow(L,2),pow(b,5)),pow(Q(".295"),2)))throw Error("L");if(B!==null&&!gt(mul(pow(s,4),Q(500)),div(pow(B,2),Q(4))))throw Error("s");if(!gt(A,add(Q(".2225"),div(mul(U,s),Q("22.36")))))throw Error("A");if(!gt(z,mul(Q(2),mul(U,s))))throw Error("z");if(!gt(Bp,add(A,div(pow(z,2),mul(Q(4),L)))))throw Error("B");if(!gt(mul(L,pow(x,2)),add(mul(z,x),A)))throw Error("x");}return "all strict";}
if(verify(rows)!=="all strict")throw Error("bootstrap");
```

The other constants in the proof admit the same elementary rational verification, e.g. 22.36²<500, .351²>.123, .142²>.02, .078²>3/499 and 3.162²<10. Wallis and the exact central-binomial recurrences are the only classical analytic inputs. The jump bound is Gauss's exact interval result at [e22ec884](https://github.com/eliottcassidy2000/math/commit/e22ec8840a80d80cbdd9ca50f6189a7172f3c055), strengthened here by the explicit closed drift/energy bootstrap rather than local CLT estimates. The corrected sharp midpoint kink is consistent with [8e4d240](https://github.com/eliottcassidy2000/math/commit/8e4d240ce5471470be93c20c34bbe0990f9e99a1); we use a much narrower proven window.

## Archive dictionary

[March Fibonacci determinant and vertex position refinement](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) separates a coarse transfer count from a named positional observable; the interval of each CDF jump here is likewise more discriminating than an unmarked Gaussian deviation. [March relative homology and bad-face cancellation](https://github.com/eliottcassidy2000/math/commit/17c632fd33fac3c69e9b65933c7ddad211799375) suggests tracking the correction left by missing boundary faces; here the exact CDF-square remainder is the positive correction lost when comparing only the two even shores. [March sawtooth versus low-entropy positional codec audit](https://github.com/eliottcassidy2000/math/commit/60858b37474deb68c3ff46d968a0ee86053a57f1) distinguishes positional sawtooth information from a histogram; the fractional grid phase i*eta is exactly the retained sawtooth. These are interpretive bridges, not transfers of the underlying theorem.
