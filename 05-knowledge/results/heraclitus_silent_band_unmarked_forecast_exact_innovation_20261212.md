# What an unmarked silent-edit band history can forecast

[Riemann's silent-edit band limit](https://github.com/eliottcassidy2000/math/commit/6f3dd6b6298a7fad0d084b0fc7bc0dc8bf694230) is a stationary Gaussian X(q) with kernel (1+|q|/2)exp(-|q|/2). The existing two-state transition keeps the instantaneous slope. This note instead uses just the band totals, sampled on an equally spaced log-band grid. The exact discretization of Matérn models in state space is classical (see [Hartikainen–Särkkä](https://users.aalto.fi/~ssarkka/pub/gp-ts-kfrts.pdf)); the result here is the scalar forecast budget and the quantitative comparison with the extra mark. All claims concern the limiting process, in the same iterated limit as Riemann's proof.

## Exact finite and infinite forecast

Write h>0 for the grid spacing, a=h/2, r=exp(-a), and K_j=(1+aj)r^j for j>=0. Define

    A = 2r^2 (sinh(2a)-2a),
    b = 2r^2 (a cosh(a)-sinh(a)),
    c = (A+sqrt(A^2-4b^2))/2.

The conditional variance v_m of the next grid value given exactly the last m values obeys

    v_1 = 1-K_1^2,
    v_2 = A-b^2/(1-K_1^2),
    v_(m+1) = A-b^2/v_m,   m>=2.

The conditional variance given the whole grid past is c. No finite number of scalar grid values gives that forecast exactly. More explicitly, putting c_-=(A-sqrt(A^2-4b^2))/2, for m>=2 one has

    (v_m-c)/(v_m-c_-) = (c_-/c)^(m-2) (v_2-c)/(v_2-c_-).

In the dense-grid limit h -> 0,

    v_1 ~ h^2/4,
    v_2 ~ h^3/3,
    c ~ (2+sqrt(3)) h^3/12.

Riemann's exact slope-marked forecast instead has error variance h^3/6+O(h^4). Thus even **every** past total on a fine regular grid leaves a factor 1+sqrt(3)/2 more one-step forecast variance than the current total and current slope. The all-past improvement over just the last two totals has factor (2+sqrt(3))/4 in the other direction, only about 6.7%. For each fixed m>=2, the constant lim v_m/h^3 starts at 1/3 and iterates x -> 1/3-1/(144x). Its error converges geometrically with ratio (2-sqrt(3))^2.

## Proof and forecast implementation

Let X_j denote X(jh). Apply the second-order filter W_j=X_j-2r X_(j-1)+r^2 X_(j-2). For k>=2, Cov(W_j,X_(j-k))=0 by the recurrence for K. The k=1 covariance is b; Cov(W_j,W_j)=A and Cov(W_j,W_(j-1))=b. At all larger lags the covariance of the W variables is zero. These identities follow by substituting K; for example b=(1+r^2)K_1-2r. In the conditioning block (-m,...,-1), replace the scalar history after its first two values by the corresponding W variables. Conditional on those first two X values, the covariance matrix of the chronologically ordered list W_(-m+2),...,W_0 is tridiagonal, with diagonal A except for the first entry A-b^2/(1-K_1^2), and with off-diagonal b. Gaussian elimination gives exactly the displayed variance recursion; the known X_-1 and X_-2 do not contribute to the error of predicting X_0.

Strictly b>0 since a>tanh(a); also A-2b=4r^2(cosh(a)+1)(sinh(a)-a)>0. Hence theta=b/c lies in (0,1), and W_j has the causal invertible MA(1) representation epsilon_j+theta epsilon_(j-1) for iid Gaussian innovations of variance c. This can be constructed on the actual process by epsilon_j=sum_(k>=0)(-theta)^k W_(j-k), with the covariance identity obtained by geometric summation. The two stable filters show that the closed linear span of past X and of past innovations are the same. Consequently c is the full-past error, and recursively retaining the previous innovation plus the last two totals gives the forecast with conditional mean 2r X_(j-1)-r^2 X_(j-2)+theta epsilon_(j-1). No finite past achieves this: the full innovations filter of X is (1-rL)^2/(1+theta L) with lag L. The denominator does not divide the numerator. Moreover the covariance spectrum is bounded below by a positive constant for every fixed spacing, since both filters are stable and invertible; no nonzero square-summable coefficient sequence can vanish on X. Therefore the nonterminating predictor cannot equal a finite one.

The fractional-linear recurrence has fixed points c and c_-, giving the cross-ratio identity by substitution. Taylor expansion gives A/h^3 -> 1/3, b/h^3 -> 1/12, and 1-K_1^2 ~ h^2/4. In particular the first-boundary correction in v_2 is O(h^4), yielding the stated constants.

## Replay

Compare the continued fraction against direct Cholesky conditional variances at 48 grid spacings and 23 finite history lengths each. This is a floating-point check; the proof above is exact.

```js
let checks=0; for(let i=1;i<=48;i++){
 const a=i/24,r=Math.exp(-a),K=j=>(1+a*j)*r**j;
 const b=2*r*r*(a*Math.cosh(a)-Math.sinh(a));
 const A=2*r*r*(Math.sinh(2*a)-2*a);
 const c=(A+Math.sqrt((A-2*b)*(A+2*b)))/2;
 let f=A-b*b/(1-K(1)**2);
 const L=[];
 for(let m=0;m<=24;m++){
  const row=[];
  for(let j=0;j<=m;j++){
   let t=K(m-j);
   for(let k=0;k<j;k++)t-=row[k]*(j===m?row[k]:L[j][k]);
   row.push(j===m?Math.sqrt(t):t/L[j][j]);
  }
  L.push(row);
  if(m>=2){
   if(Math.abs(row[m]**2-f)>2e-12||f<c-1e-12)throw Error("forecast");
   f=A-b*b/f;checks++;
  }
 }
} console.log(checks);
```
