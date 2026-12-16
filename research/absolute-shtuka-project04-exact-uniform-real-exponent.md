# Project 04: the worst real Serre WB exponent occurs at the smallest A

The original [P.M72190 / w405827](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M72190.lean) composes two inequalities with a cutoff at A^600. [Heraclitus's reconstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2a725e1bed78e1f5c19932e090adb717ee74d869/sources/heraclitus_project04_serre_wb_sharp_real_cutoff_193.md) proves that 193 is the least integer cutoff exponent at this real interface and gives the exact height interval. The new result is that the least *real* uniform exponent is attained at A=10^30,d=1 and belongs to (192.45,192.47). Moreover the exact pointwise exponent decreases strictly with A to 1200/7. This concerns the five stated real inequalities only, not a revised Lean file, a stronger arithmetic hypothesis, or a construction of absolute shtuka.

## From the source interface to a one-variable boundary

For A≥10^30, p=e^ell, and 1≤d≤(A/10^30)^(1/7), use the notation of the source reconstruction:

    J = 10^33 d^7 ell^3 / p^(1/4)
    D0 = d ell + d log 6 + 80 d^2 + 2 d^3 ell + d^2 log d + J
    a  = 3600 A ell [2 d^2/(p+1) + 10^33 d^7 / p^(1/4)]
    K  = 3600 ell [1 + A(1+D0)] − 1.

For p≥A^gamma with gamma=1200/7, one has a<10^(−30), J<10^(−30), uniformly. Indeed ell≤4000 p^(1/4000), A²≤p^(2/gamma), and 1/4−2/gamma−1/1000>1/5. As p≥10^(30gamma), these imply p^(1/4)>10^40 A² ell^4. Substitute d^7≤A/10^30 in the expressions for a and J.

At fixed A,p the largest feasible height is H=K/(1−a), and both H and d+H increase in d on this range since D0 and a increase, and K>0. Thus the worst d is exactly d_max=(A/10^30)^(1/7). The interface is feasible there iff 10^700(d+H)^120≥p; intermediate quantities can be taken at the displayed upper bounds and h=H. Any smaller d cannot make an infeasible pair feasible. We need only consider p≥A^gamma to find the largest feasible p, since the boundary is already feasible at A^gamma as seen below.

Set t=log A, alpha=log_A p, ell=alpha t, and now take d=d_max. Normalize the height by writing

    W(t,alpha) = (d+H)/(7200 A d^3 ell^2)
               = d/(7200 A d^3 ell^2) + (K/(7200 A d^3 ell^2))/(1−a).

The normalized K is exactly

    1 + 1/(2d²) + log 6/(2d² ell)
      + (80+log d)/(2d ell) + 1/(2d³ ell)
      + (1−1/(3600 ell))/(2A d³ ell)
      + J/(2d³ ell).

In particular W≥1. At fixed t every term here is nonincreasing in ell≥gamma t, including J/(2d³ ell), proportional to ell² exp(−ell/4). The feedback a decreases there as well. Thus W is nonincreasing in alpha. At fixed alpha≥gamma, all these terms are also nonincreasing in t≥30 log 10. The only terms needing care are (80+log d)/(d ell), whose logarithmic derivative is 1/[7(80+log d)]−1/7−1/t<0, the J term (logarithmic derivative 4/7+2/t−alpha/4<0), and a. The latter's two positive terms have logarithmic derivatives 1+2/7+1/t−alpha p/(p+1) and 2+1/t−alpha/4, both negative. The factor (1−1/(3600 ell))/ell is decreasing for ell in this range.

Define

    F(t,alpha) = B + 240 log(alpha t) + 120 log W(t,alpha)
                      − (alpha−gamma)t,
    B = (700−10800/7) log 10 + 120 log 7200.

This is exactly the logarithm of 10^700(d+H)^120/p. It is strictly decreasing in alpha, since F_alpha≤240/alpha−t<0. At alpha=gamma, F>240 (use log 10 in (2.30,2.31), log 7200>8 and gamma t>10^4), and F→−∞ as alpha→∞. There is a unique zero alpha_*(t)>gamma. It is the actual feasible boundary, not just an upper estimate.

At this zero (alpha_*−gamma)t = B+240 log(alpha_*t)+120 log W >240 by the same lower bound. Since W is nonincreasing in t, F_t≤240/t−(alpha_*−gamma)<0 at the zero. Implicit differentiation, or comparing F(t,alpha_*) for larger t, proves alpha_*(t) strictly decreases. It tends to gamma: for every fixed alpha>gamma the negative linear term in F dominates, since W is bounded from above and log(alpha t) grows only logarithmically. Thus the global worst exponent is uniquely at t=30 log 10,d=1.

## Exact bracket at the worst point

At d=1,A=10^30, in the bracket under test let Y=3600 ell(81+log 6+3ell). The exact d+H lies between A Y and (1+10^−6) A Y by the bounds on J,a and the displayed formula for K. At alpha=192.45 the lower estimate gives F>0; at alpha=192.47 the upper estimate gives F<0. The following integer replay certifies the logarithm brackets and these comparisons without computing the enormous p as a floating number. Multiplying the powers by ten clears the rational exponent in the base-ten comparison.

```js

const S=10n**14n,T=10n**8n;
function logcheck(a,b,L,U){
 let z=0n; const n=100n;
 for(let i=0n;i<n;i++){let j=2n*i+1n;z+=2n*S*a**j/(j*b**j);}
 const j=2n*n+1n;
 const tail=2n*S*a**j*b*b/(j*b**j*(b*b-a*a))+1n;
 if(!(z>L*(S/T)&&z+n+tail<U*(S/T)))throw Error("log bracket");
}
logcheck(9n,11n,230258509n,230258510n);
logcheck(5n,7n,179175946n,179175948n);
function powerBase(A,ln10,ln6,upper){
 const n=30n*A*ln10, q=100n*T;
 let a=3600n*n*(81n*q+100n*ln6+3n*n),b=q*q;
 if(upper){a*=1000001n;b*=1000000n;}
 return [a,b];
}
for(const [A,sign] of [[19245n,1],[19247n,-1]]){
 const [a,b]=powerBase(A,sign>0?230258509n:230258510n,sign>0?179175946n:179175948n,sign<0);
 const lhs=a**1200n,rhs=b**1200n*10n**(3n*A-43000n);
 if((lhs>rhs?1:-1)!==sign)throw Error("root bracket");
}
console.log("exact: 192.45 < exponent < 192.47");

```

A noncertifying numerical approximation is 192.46005099. The exact boundary statement and certified interval do not require that approximation, nor do they turn a feasible real tuple into an elliptic curve.
