# A fixed terminal gap bank freezes under growing ternary pins

This answers the [two-gap question raised by Heraclitus](https://github.com/eliottcassidy2000/each-problem/commit/a167e5a45d157aef54ff563557ad897e92bfc134). All gaps preceding the terminal block stay fixed. After removing the fixed contribution and stripping the known power of three, the new terminal contribution is multiplied by a known dyadic unit. Thus retaining the earlier root does not change the following test.

For two independent positive geometric gaps A,B with mass (1-r)r^(g-1), the normalized value is Z=(2^B+3)/2^(A+B). Pin its first m ternary digits to those of 5/4. The pair (1,1) has this pin for all m with probability (1-r)^2. For any different pair let S=A+B. The positive integer 5*2^(S-2)−(2^B+3) must be divisible by 3^m and is less than (5/4)*2^S. Hence S>m log_2(3)−log_2(5/4). The conditional mass of all other pairs is O_r(m r^(m log_2(3))) by the negative binomial tail divided by (1-r)^2. The next trit is therefore at total variation at least 2/3−O_r(m r^(m log_2(3))) from uniform, even though neither gap was conditioned on separately. The pin itself has nonvanishing probability. The smallest total durations for an actual next-trit change at m=1,...,10 are 3,4,8,15,16,65,54,70,176,153 (replay below).

## Growing banks

Write theta=log_2 3 and mu=1/(1-r). Let a terminal bank consist of d<=beta*m geometric gaps, with beta<theta/max(theta,mu), partial sums S_i and value Z_d=sum_{i=1}^d 3^(i−1)2^(−S_i).

Choose eta>0 so beta*max(theta,mu)+3 eta<theta. Geometric gaps have an exponential moment near zero. A Chernoff bound and union over i<=d show that |S_i−mu*i|<=eta*m simultaneously except with probability O(exp(−c m)). On that event S_d<=mu*d+eta*m and log_2(max(1,Z_d))<=(theta−mu)_+ d+eta*m+O(log m). Take any two such typical values with the same residue modulo 3^m. Multiply their difference by 2^max(S_d,S'_d): the resulting integer has magnitude <3^m for large m and is divisible by 3^m, hence zero. Thus the first m digits predict the entire rational terminal value with probability 1−O(exp(−c m)). Testing whether this predictor agrees with a subsequent block of h trits gives joint TV at least 1−3^(−h)−O(exp(−c m)) from the law replacing the block by independent uniform trits.

At fair gaps the sufficient freezing range is beta<log_2(3)/2. When the mean gap is at most theta it is beta<1. These are not converse mixing claims. This leaves other registers and longer moving banks open; it says nothing about convergence of positive-integer orbits.

```js
for(let m=1;m<=10;m++){
 const M=3n**BigInt(m),N=3n*M;
 let first=null;
 for(let s=3;s<=180&&!first;s++) for(let b=1;b<s;b++){
  const diff=5n*(1n<<BigInt(s-2))-(1n<<BigInt(b))-3n;
  if(diff%M===0n && diff%N!==0n){first=[s-b,b,s];break;}
 }
 if(first===null)throw Error("missing witness");
 console.log(m,first);
}
```
