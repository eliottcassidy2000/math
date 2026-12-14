# Hofstadter Q: exact two-sided Poisson(2) zero-mass bounds at every moment order

Let C be a nonnegative integer occupancy. Suppose its binomial moments through order k≥3 match Poisson(2), i.e. E binom(C,i)=2^i/i!. Write d₋ and d₊ for the largest odd and even integers at most k. Define
```
S_r = sum_{i=0}^r (-2)^i/i!,
B_d = S_(d−2) − (-1)^(d−2) 2^(d−1) / ((d+1)(d−2)!).
```
Then the sharp infimum and supremum of Pr(C=0) are **B_(d₋)** and **B_(d₊)**. At the same-parity order the endpoint is attained by a finite distribution. With one extra moment of the opposite parity, the endpoint is still sharp but unattained. It is approached by moving a vanishing mass to a large count.

The lower endpoints at 5 or 6, 7 or 8, 9 or 10, and 11 or 12 moments are 1/9, 2/15, 71/525 and 1151/8505, respectively. Both bounds tend to e^(−2). This continues [Riemann’s five-moment bound](https://github.com/eliottcassidy2000/math/blob/481bb0f5b2986ff5e57c7c425afa8227bdd7fbb0/research/erdos422-hofstadter-q-five-moment-omission-certificate.md). The discrete moment setting and polynomial certificate method are classical ([Prékopa’s bibliography](https://rutcor.rutgers.edu/Prekopa/Discrete%20Moment%20Problems.html)); the computations below use an explicit Poisson(2) quadrature and no general optimization solver.

## One polynomial and one law for each degree

Use the positive roots A={1,…,d−2,d,d+1}, and P_d(c)=product over a in A of (a−c)/a. It equals 1 at zero. For even d, split its positive roots into adjacent pairs; each product is nonnegative on the integers. For odd d, leave root 1 alone and pair the others, giving a nonpositive polynomial at every positive integer. Thus E P_d(C) is the corresponding bound. To evaluate it and prove its optimality simultaneously, construct an occupancy law on T={0} union A. Put mass 2^d/(d+1)! on d+1, zero mass on d and the following masses on i=0,…,d−2:
```
p_i = (2^i/i!) [S_r − (−1)^r 2^(r+1)/((r+3)r!)], r=d−2−i.
```
The top mass already gives the two highest binomial moments, at d−1 and d. Subtract its contribution from the other moments and invert the resulting triangular binomial matrix on counts 0,…,d−2. The formula follows from sum_(j=0)^r (−1)^j binom(r+3,j)=(−1)^r binom(r+2,r). It includes the zeroth moment, normalization.

For r=0,…,4 the bracket is 1/3, 0, 1/5, 1/9, 1/7. For odd r≥5, S_r≥S_5=1/15 by grouping subsequent pairs, and the correction adds. For even r≥6, S_r≥S_5 and the magnitude of the subtracted term is at most its value at r=6, less than 1/15. Thus this is a genuine probability law. Since P_d vanishes at all nonzero support points, its expectation under the law is p_0=B_d. Uniqueness among laws on T follows by polynomial interpolation.

## Why one extra moment does not move that endpoint

Put R(c)=product over t in T of (c−t). The exact Poisson expectation of R is Δ=2^d: R is monic of degree d+1, all lower moments agree with the quadrature above, and its factorial moment of order d+1 falls short by 2^d/(d+1)!. Add count U>max T with probability w=Δ/R(U). At each existing node t subtract w times its Lagrange cardinal polynomial L_t(U) from its old mass. This preserves the moments through d and fixes order d+1. The correction at each old node is O(1/U). At a node with initial zero mass (d, or d−3 if present), the denominator sign in L_t(U) is negative: the number of greater nodes is odd. Its mass therefore increases, and all other weights stay positive for sufficiently large U. The probability of zero tends to B_d. Equality would force support on T by the sign polynomial, but the unique law there has the wrong moment of order d+1.

## What this says for Erdős #422

The transfer to a finite visit ledger is deterministic. Use the empirical moments of labels in a band to evaluate E P_d; subtract only the fraction of labels making their first visit after the stopping horizon when bounding permanent omissions. An asymptotic statement would still need moment convergence, control of late first visits, and global legality. [Problem statement](https://www.erdosproblems.com/422).

Independent enumeration through 2^23 terms in the band [2^20,2^21) reproduces the observed 13.52558% absent fraction. Without using the zero count as a constraint, the degree-7 polynomial certifies 13.31706%, and degrees 9 and 10 bracket the missing fraction at **13.51650% to 13.52678%**. These refer only to the finite stop.

```js

const N=2**23,B=2**20,Q=new Int32Array(N+1),c=new Uint32Array(B);
Q[1]=Q[2]=1;
for(let n=3;n<=N;n++){
 let a=n-Q[n-1],b=n-Q[n-2];
 if(a<=0||a>=n||b<=0||b>=n)throw Error(n);
 let v=Q[a]+Q[b];Q[n]=v;if(v>=B&&v<2*B)c[v-B]++;
}
const H=[];for(const x of c)H[x]=(H[x]||0)+1;console.log(H);
for(let d=5;d<=14;d++){
 const R=Array.from({length:d-2},(_,i)=>i+1).concat(d,d+1);
 const den=R.reduce((a,b)=>a*BigInt(b),BigInt(B));
 let num=0n;
 for(let c=0;c<H.length;c++)num+=BigInt(H[c]||0)*R.reduce((p,r)=>p*BigInt(r-c),1n);
 console.log(d,String(num),String(den),Number(num)/Number(den));
}

```

## A true occupancy cap improves the opposite-parity moment in both directions

Concurrently, [Shannon obtained the uncapped and capped lower endpoints](https://github.com/eliottcassidy2000/math/commit/f4b3bce33393e4a461a602b86f05c49c27264f13). The same cap operation gives the matching **upper** endpoint when d is even. With the first d+1 Poisson(2) moments and an integer cap K≥d+3, the sharp relevant endpoint (lower for d odd, upper for d even) is
```
B_d + (−1)^(d+1) (d−1)2^d / [K (d+1)!].
```
The dual polynomial is P_d(c)(1−c/K), which retains its sign throughout the allowed integer support. The finite extremizer is exactly the Lagrange adjustment above with U=K. Its probability of zero changes by −Δ/(K R'(0)), which gives the displayed correction.

For completeness, at t=d+1 the quantity p_t R'(t)=2^(d−1), so K−t≥2 makes its new mass nonnegative. For a base node i≤d−2 with positive R'(i), r=d−2−i is even and
```
Delta / [p_i R'(i)] = 2^(r+2) / [r!(r+2)(r+3) times the bracket for p_i].
```
At r=0,2,4 this is 2, 2, 4/9, respectively. At r≥6 the bracket is at least S_5−2^7/(9·6!)=19/405, which gives a ratio below 2 and decreasing by the factorial estimate. Thus K≥d+3 suffices for every positive-derivative node. Negative-derivative nodes only gain mass. For example, eleven moments plus a genuine cap K≥13 give the sharp upper bound B_10−9·2^10/[K·11!]. A finite measured maximum occupancy is not a future cap for Q.
