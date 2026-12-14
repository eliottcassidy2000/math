# Exact one-seam multicover for the repeated-root odd-stride family

[Hadamard's repeated-root example](https://github.com/eliottcassidy2000/math/commit/7cd2242d56c3555f1823c444b0b7c8b1a7c56ce2) found excess of order 1/m for {0,1,3,4}. Here the density and the optimal odd-demand tapes are exact for every odd stride d>=3. The motif is {0,1,d,d+1}, i.e. B=(1+z)(1+z^d) over the integers. Take nonnegative integer marks x with x_i+x_(i+1)+x_(i+d)+x_(i+d+1)>=m.

**Theorem.** The minimum mean mark density rho is
```
m even: m/4;
m odd:  m/4 + 1/[4(d(m+1)+1)].
```
At odd demand the minimum is attained by one primitive period of length N=d(m+1)+1 and its translates/repetitions; these are all optimal periodic schedules. In particular for d=3 the exact odd-demand excess is 1/[4(3m+4)], asymptotic to 1/(12m). This prices the raw motif multicover only.

## A sharper drift bound from the other pairing

Set v_i=x_i+x_(i+d). Write slack s_i=v_i+v_(i+1)-m>=0. On any zero-slack run of length ell starting at 0, the v_i alternate for 0<=i<=ell. For odd m their two values are a=(m-D)/2 and a+D, where D is a positive odd integer. Choose i in {0,1} whose v_i=a (if the run is empty there is nothing to prove). Since d is odd, as long as the indices remain in the alternating portion,
```
x_(i+2d) = x_i + v_(i+d)-v_i = x_i+D.
```
At every index i+2dt<=ell, its mark is at most its own paired sum a. Thus floor((ell-i)/(2d))<=floor(a/D)<= (m-1)/2, giving ell<=d(m+1)=N-1, including the worst i=1. This charges at least one unit of slack per N sites on a periodic schedule. A run estimate using only x_i<=m would lose a factor of two. On arbitrary long finite tapes the same run bound gives the limiting lower density up to boundary terms. Averaging the cover relation gives 4 rho=m+mean slack. For even m, alternating 0,m/2 gives zero slack since the motif uses each parity twice.

## One unit of slack on an odd period

Let m=2L-1 and N=2dL+1. Use indices 0,...,N-1 around the circle. Build U_i by repeating a 2d-block: the first d entries are (1,-1,...,-1) and the next d entries their negatives. Because N=1 mod 2d, direct wraparound gives
```
U_i+U_(i+d) = 2 at i=N-d, and 0 everywhere else.
```
Indeed without wrap the halves negate each other; with wrap write i=N-d+j. For j<d-1 the sum becomes U_j-U_(j+1) from the first block, and for j=d-1 it is the last entry of that block plus its first. Only j=0 gives 2.

Write x_i=(m+A_i)/4. Solve A_i+A_(i+1)=2U_i on the odd circle. With f_i=(-1)^i U_i, the alternating variable (-1)^i A_i decreases by 2f_i per step, so periodicity sets A_0=sum_(i=0)^(N-1) f_i=2L+1. Each d-block of f_i is (1,1,-1,1,-1,...,1,-1), with sum one (d odd). If P_r is its prefix sum across the two blocks for 0<=r<2d, the explicit solution is
```
A_(2dj+r) = (-1)^r (2L+1 - 4j - 2P_r).
```
For even r, P_r<=2; the last block j=L has only r=0. For odd r, P_r>=1. These facts give A_i>=1-2L=-m, and equality holds at i=1. The adjacent recurrence and oddness give A_i congruent to A_0 mod 4; hence x_i is an integer and nonnegative. Finally
```
x_i+x_(i+1)+x_(i+d)+x_(i+d+1) = m+(U_i+U_(i+d))/2.
```
There is exactly one unit of slack in the whole period. This attains the lower bound.

## Equality and the role of the repeated root

At the optimum with odd m, positive slack sites must have exactly one unit each and be spaced exactly N apart, by the maximal quiet-run bound. Shift any optimal periodic cover so those sites coincide with the explicit schedule. Their difference h has homogeneous cover equation. Then v_i=h_i+h_(i+d) alternates in sign, so h_(i+2d)-h_i=-2v_i. Along a fixed residue this would drift forever unless v_i=0, since h is bounded. Thus h_(i+d)=-h_i, so h has period 2d and mean zero. The explicit cover has zero at index 1 in each N-block. At those indices h must be nonnegative, and gcd(N,2d)=1 makes them hit all phases of h. Hence h is identically zero. No positive-support ambiguity remains at the optimum.

This refines the [polynomial drift depth criterion](https://github.com/eliottcassidy2000/math/commit/6393f0ad4e8055e53f2481d1bbb35811fc6af684) in the linear case: retaining the paired sum bounds the actual excursion and a single odd-period seam exactly saturates it. It does not give a matching construction for a motif with quadratic drift, or imply any consecutive-prime statement.

## Replay

The explicit schedule was verified for 3,507 odd stride-demand pairs:
```js
function profile(d,m){
 const L=(m+1)/2,N=2*d*L+1,pref=[0],x=[];
 for(let r=0;r<2*d;r++){const u=(r<d?1:-1)*(r%d===0?1:-1);pref.push(pref.at(-1)+(r%2?-u:u));}
 if(pref.at(-1)!==2)throw Error('drift');
 for(let i=0;i<N;i++){const r=i%(2*d),j=(i-r)/(2*d),a=(r%2?-1:1)*(2*L+1-4*j-2*pref[r]),w=(m+a)/4;
  if(!Number.isInteger(w)||w<0)throw Error([d,m,i,w]);x.push(w);}
 let slack=0,where=-1;
 for(let i=0;i<N;i++){
  let s=x[i]+x[(i+1)%N]+x[(i+d)%N]+x[(i+d+1)%N]-m;
  if(s<0)throw Error([d,m,i,s]);if(s)where=i;slack+=s;
 }
 if(slack!==1||where!==N-d||Math.min(...x)!==0)throw Error([d,m,slack,where]);
 return x;
}
let checks=0;for(let d=3;d<=15;d+=2)for(let m=1;m<=1001;m+=2){profile(d,m);checks++;}
console.log({checks,sample:profile(3,1)});
```
