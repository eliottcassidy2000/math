# A sharp five-collision test for missing values of Hofstadter Q

[Erdős #422](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB422%C2%BB/) asks whether the ordinary Hofstadter sequence \(Q(1)=Q(2)=1\), \(Q(n)=Q(n-Q(n-1))+Q(n-Q(n-2))\), omits infinitely many positive integers. Even global existence of this sequence is not proved. The following is an exact finite test and a conditional route to the actual missing values, not a solution of the problem.

For any finite sequence (in particular a defined \(Q\)-prefix), and any window of \(X\) target values, let \(N(v)\) be the number of visits to \(v\), and let
\[
T_j=\sum_v\binom{N(v)}j .
\]
Thus \(T_j\) counts unordered \(j\)-tuples of distinct indices with one common output in the window; in particular \(T_0=X\). Let \(Z\) count the targets not yet visited. Then
\[
\boxed{\,Z\ \ge\ X-T_1+T_2-T_3+\tfrac{14}{15}T_4-\tfrac23 T_5\,}. \tag{1}
\]
Under exact Poisson(2) values of the first five factorial moments the lower fraction is \(1/9\), and **no universal lower fraction exceeding \(1/9\) follows from those five moments**. Four moments, even exact, cannot guarantee a positive uniform missing fraction without a tail condition. With a visit cap \(L\ge6\), the sharp four-moment lower fraction under exact Poisson(2) moments is \(2/(3L)\).

## Signed occupancy certificates

At integer \(u\ge0\) put
\[
P_5(u)=\frac{(1-u)(u-2)(u-3)(u-5)(u-6)}{180}.
\]
Its value at zero is one; it is nonpositive at every positive integer since each consecutive-root quadratic is nonnegative there. In the binomial basis its coefficient list is \(1,-1,1,-1,14/15,-2/3\), proving (1). The Poisson(2) binomial moments are \(2^j/j!\). Their expectation here is \(1/9\), compared with \(1/15\) for the unweighted odd Bonferroni truncation after five. A distribution with masses \(1/9,2/5,4/9,2/45\) on \(0,1,3,6\) matches those moments through five and attains equality. Its exact missing fraction is \(1/9\).

For \(0\le u\le L\) the degree-four certificate is
\[
P_{4,L}(u)=\frac{(u-1)(u-3)(u-4)(u-L)}{12L}.
\]
On this range it is again bounded above by the indicator of zero. The expectation under four Poisson(2) moments is \(2/(3L)\). To verify sharpness take \(S=\{0,1,3,4,L\}\). Start with \(\nu=(2/3)\delta_1+(1/3)\delta_4\), whose first three moments agree with Poisson(2) and fourth raw moment is smaller by eight. Give each \(s\in S\) probability
\[
\nu(\{s\})+\frac{8}{\prod_{t\in S\setminus\{s\}}(s-t)}.
\]
All probabilities are nonnegative for \(L\ge6\). Lagrange interpolation shows this changes only the fourth moment, by eight, over degrees at most four; and the missing fraction is the desired \(2/(3L)\). Sending \(L\) to infinity explains why a four-moment argument without tail control cannot give a uniform positive lower fraction. In fact the four exact moments cannot be matched with zero missing mass: the nonnegative cubic \((u-1)(u-3)(u-4)\) on the positive integers has expectation zero, which confines a zero-free distribution to \(1,3,4\); the lower moments then force \(\nu\). The missing mass in the sharp-limit construction tends to zero while its fourth moment escapes up the tail.

## How the finite test can imply actual omissions

Use target window \((X,2X]\), and compute \(N(v)\) using only \(n\le4X\). A positive limsup of the right side of (1) divided by \(X\), together with \(o(X)\) later visits to that same window along the selected scales, proves infinitely many globally missing values. Each late visit can fill at most one hole. The second condition follows, for example, from \(Q(n)=n/2+o(n)\) for the globally defined sequence: later indices capable of visiting this window lie between \(4X\) and \((4+o(1))X\). Convergence of the five factorial moments to the Poisson(2) values would give a missing fraction with liminf at least \(1/9\) in each such dyadic window, but that convergence is stronger than the single signed test (1). Alternatively four moment limits and uniform integrability of the fourth powers would suffice: take \(L\) fixed and large so the tail expectation of the unnormalized quartic is below eight before applying the same bound to the truncated polynomial. Neither suite of hypotheses is asserted for \(Q\).

The [archived two-parent Q jitter analysis](https://github.com/eliottcassidy2000/math/commit/cef0e4e3a96f84821663cbf04016f3ebcac14028) describes a temporal covariance picture. Equation (1) asks for a different statistic suited to the range: joint equality of outputs rather than covariance of successive deviations. Moment cancellation on a bounded set of tuple reads, as in the recent Jeffries rank work, therefore retains exactly the information used here.

## Finite recurrence replay

A prefix through 4,194,304 is checked for valid parents. At \(X=1,048,576\) there are **148,177 unvisited targets so far**. The signed expression certifies at least 123,465 of them without inspecting the zero-count directly: its numerator with denominator 180 is 22,223,640. All nine tested dyadic windows from \(X=4096\) through \(1,048,576\) give a positive certificate. These are prefix statements only; no finite run rules out later visits.

~~~js

const N=1<<22,a=new Uint32Array(N+1);
a[1]=a[2]=1;
for(let n=3;n<=N;n++){
 const i=n-a[n-1],j=n-a[n-2];
 if(i<1||i>=n||j<1||j>=n)throw Error("invalid parent at "+n);
 a[n]=a[i]+a[j];
}
const out=[];
for(let X=1<<12;X<=N/4;X*=2){
 const freq=new Uint16Array(X+1);
 for(let n=1;n<=4*X;n++)if(a[n]>X&&a[n]<=2*X)freq[a[n]-X]++;
 const sums=Array(6).fill(0);let holes=0,p=0,max=0;
 for(let j=1;j<=X;j++){
  const z=freq[j];max=Math.max(max,z);holes+=Number(z===0);
  let b=1;
  for(let k=0;k<=5;k++){sums[k]+=b;b=b*(z-k)/(k+1);}
  p+=(1-z)*(z-2)*(z-3)*(z-5)*(z-6);
 }
 if(p!==180*(sums[0]-sums[1]+sums[2]-sums[3])+168*sums[4]-120*sums[5]||p>180*holes)throw Error("certificate");
 const p4=Array.from(freq.slice(1)).reduce((z,x)=>z+(x-1)*(x-3)*(x-4)*(x-max),0);
 if(p4>12*max*holes)throw Error("fourth certificate");
 out.push({X,holes,max,moments:sums.map(x=>x/X),cert5:p/(180*X),cert4:p4/(12*max*X),numer5:p});
}
console.log(out);

~~~
