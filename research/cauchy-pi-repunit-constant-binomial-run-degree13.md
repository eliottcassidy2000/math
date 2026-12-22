# Longest constant nonzero binomial run controls periodic repunit approximants

2026-12-22, Cauchy. Complement to exact squared/quartic metric [68d2484](https://github.com/eliottcassidy2000/math/commit/68d2484791adbc12e2a8877bced3261b60ef90df) and cubic metric [3540c23](https://github.com/eliottcassidy2000/math/commit/3540c2338b45899ae86ff3b3cf91e355da0d35c2). This treats a restricted but infinite family of clean periodic target words; it does not claim an unrestricted exact metric or a pi-tail approximation.

## The new degree-13 witness

Let B=10^h, H=B-1, Q=H^13, with h any positive odd integer. Set
 P(B)=B^5+B^6+B^9+B^10, R16(B)=1+B+...+B^15.
The number x=2/3+P(B)/(B^16-1) has only digits 6 and 7: each of the 16 D-digit blocks has all digits six except four independently marked final digits. Here D=h.

Define the explicit polynomial
```
R = 208 -286 B +298 B^2 -132 B^3 +76 B^4 +12 B^5
    +12 B^6 +76 B^7 -132 B^8 +298 B^9 -286 B^10 +208 B^11.
u = 2Q/3 + (H^12 P - R)/R16.
```
Then u is an integer, gcd(u,Q)=1, and
```
|u/Q-x| = |R|/(Q R16) ~ 208 B^(-17) ~ 208 Q^(-17/13).
```
The power-series mark achieves four extra base-B places; among fixed periodic one-mark-per-block patterns and primitive Q-grid points this fourth extra place is sharp at order 13, even allowing arbitrary period length. The four extra places first appear at this order, through every order 22 tested below.

## General mechanism

Let r=s+1>=2, and choose any nonconstant periodic binary word b_0,...,b_(m-1) of fixed length m (least significant position first). Put P(B)=sum b_j B^j, R_m(B)=(B^m-1)/H, and x=2/3+P/(B^m-1), always a clean rational. Divide in Z[B]:
 H^s P = T R_m + R, deg R<m-1.
Write cyclic convolution coefficients c_j=sum_(k=0)^s (-1)^(s-k) binom(s,k) b_(j-k mod m). Since B^m=1 and R_m=0 in the quotient, the actual remainder has coefficients R_j=c_j-c_(m-1) for 0<=j<m-1.
The exact grid numerator nearest x for all sufficiently large B is u=2Q/3+T(B), Q=H^r, since R(B)/R_m(B) tends to zero. The grid distance is |R|/(Q R_m).

Evaluate at B=1: sum_j c_j=0, hence R(1)=-m*c_(m-1) and T(1)=c_(m-1). For any prime dividing H, u mod p=c_(m-1) mod p (including p=3 since 9|H and r>=2). Thus gcd(u,Q)=1 iff gcd(c_(m-1),H)=1. In particular the terminal plateau cannot have value zero. This is the mark that rules out arbitrarily long but nonprimitive apparent approximations; a zero plateau would merely return to a coarser grid.

If the final constant nonzero run of the cyclic c_j has length ell, then deg R=m-1-ell, so the distance has exact asymptotic exponent B^(-r-ell). Conversely, every finite binary word of length s+ell with ell identical nonzero consecutive sth differences can be regarded (after reversal if needed) as a period-m=s+ell tape, so it induces such a terminal plateau. Therefore maximum possible ell is controlled by a finite local problem independent of the period length. Primitivity further restricts the common run value but never increases ell.

At s=12 the palindrome 0000011001100000 has cyclic signed coefficients
 [186,-308,276,-154,54,-10,-10,54,-154,276,-308,186,-22,-22,-22,-22].
Its terminal run has four equal nonzero values -22. Subtract -22 to get R above. The nearest numerator is primitive for every odd h because H is odd and 11 does not divide 10^h-1 for odd h. Indeed for B>=10, |R/R16|<=332/B^4<1/2, so no nearest-grid ambiguity. This is a family of actual reduced rational approximants to clean numbers.

## Exact longest-run dynamic program

Encode a length-(s+1) binary window as a vertex of the de Bruijn graph, score it by its signed binomial sum, and retain only directed edges preserving a nonzero score. Each such graph is acyclic: a directed cycle would give a periodic bit tape whose sth differences were one constant nonzero integer, contrary to their sum over a period being zero. Hence the longest increasing-length dynamic program below is exact. (This is not a conjecture based on inspecting several cyclic periods.) Reverse windows convert forward to backward differences without changing the maximal run length.

At s=1 through 21 the exact maxima are
 1, 2, 1, 2, 1, 2, 2, 2, 1, 2, 1, 4, 2, 2, 1, 2, 1, 2, 2, 2, 1.
In particular the first triple-or-longer run occurs at s=12, and it actually has length four. All values before and after refer to the unrestricted nonzero-score local maximum; only the preceding primitive witness is asserted to attain the corresponding grid exponent at every odd h.

```js
function runs(s){
 let N=2**(s+1),coef=Array.from({length:s+1},(_,i)=>{let v=1;for(let j=1;j<=i;j++)v=v*(s-j+1)/j;return ((s-i)%2?-1:1)*v}),score=new Int32Array(N),dp=new Uint8Array(N);
 for(let x=1;x<N;x++){let z=x&-x;score[x]=score[x^z]+coef[31-Math.clz32(z)]}
 function best(x){if(dp[x])return dp[x];let a=score[x],b=1;if(a){let y=x>>>1,z=y|(1<<s);if(score[y]===a)b=Math.max(b,1+best(y));if(score[z]===a)b=Math.max(b,1+best(z));}return dp[x]=b;}
 let L=0;for(let x=0;x<N;x++)if(score[x])L=Math.max(L,best(x));return L
}
console.log(Array.from({length:21},(_,i)=>runs(i+1)));
```

## Exact finite global metrics as cross-checks, not asymptotic claims

The following are exact minimum distances over all reduced numerators for indicated h,r, with all minimizers. They illustrate why generalizing the square/quartic formula outside its proved scope is not justified. The recursive hull algorithm explores the entire binary Cantor tree until a node's interval contains no reduced grid point, at which time its endpoints are genuine clean extrema and the nearest outside grid points settle that node. Termination follows from the finite outsider fences for r<=8; every comparison is rational.

|r|h|exact distance|minimizing numerators|
|--:|--:|---|---|
|5|1|12949/59049000000|45862, 39431|
|5|2|147805489/95099004990000000000000|7396578721, 6339944222|
|5|3|1497790554889/99500999000499900000000000000000000|762840993442622, 674395658786821|
|6|1|41441/531441000000000|408028, 359609|
|6|2|40390099501/941480149401000000000000000|722847535978, 637068235379|
|6|3|44423126455404101/99401498001499400100000000000000000000000000000|763082206970652778, 672717208606560779|
|7|1|1481659/4782969000000000|3672209, 3236524|
|7|2|1455890750599/93206534790699000000000000000000|71459285658628, 63172375705715|
|8|1|18444931/430467210000000000|33002917, 29175680|
|8|2|11223216490201/922744694427920100000000000000000000|7167674706770095, 6160859768299862|

```js
function gridMetric(h,r){
 let B=10n**BigInt(h),q=(B-1n)**BigInt(r);function gcd(a,b){while(b){let t=a%b;a=b;b=t}return a}
 let bestN=999n,bestZ=1n,solutions=[],nodes=0,dep=0,st=[[0n,1n,0]];let ceil=(a,b)=>(a+b-1n)/b;
 function upd(d,z,u,p,side,L){if(d*bestZ<bestN*z){bestN=d;bestZ=z;solutions=[]}if(d*bestZ===bestN*z)solutions.push({u:String(u),p:String(p).padStart(L,"0"),side,L})}
 while(st.length){let [p,z,L]=st.pop();nodes++;dep=Math.max(dep,L);let lo=(9n*p+6n)*q,hi=(9n*p+7n)*q,den=9n*z,a=ceil(lo,den),b=hi/den,first=a;
 while(first<=b&&gcd(first,q)!==1n)first++;
 if(first<=b){st.push([10n*p+6n,10n*z,L+1],[10n*p+7n,10n*z,L+1]);continue}
 let u=lo/den;while(u>0n&&gcd(u,q)!==1n)u--;if(u>0n)upd(lo-u*den,z,u,p,"lo",L);
 u=ceil(hi,den);while(u<q&&gcd(u,q)!==1n)u++;if(u<q)upd(u*den-hi,z,u,p,"hi",L);
 }
 let g=gcd(bestN,9n*bestZ*q);
 return {h,r,q:String(q),nodes,dep,N:String(bestN),Z:String(bestZ),num:String(bestN/g),den:String(9n*bestZ*q/g),solutions};
}
for(let r=5;r<=8;r++)for(let h=1;h<=3;h++)if(r*h<=19)console.log(gridMetric(h,r));
```

## Three fresh historical joins

- [March bidirectional simplex/cuboid binomial inversion](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf): the actual signed binomial row is the linear mark retained from staircase packing.
- [October circulant tournament connection words as rational Collatz cycles](https://github.com/eliottcassidy2000/math/commit/a551aed5d01e24087c2ece50e9e3680a07aa5fd7): cyclic shifts are physical operations on periodic words; denominator arithmetic must retain the actual word.
- [Pentagon run-factorial obstruction and binary selector criterion](https://github.com/eliottcassidy2000/math/commit/54ae9b181b1613ae1def6f3f8edc962e4efb1943): run length is a measurable constraint lost by anonymizing a local visit.

The new structural distinction is the *nonzero* plateau: an arbitrarily long zero run yields fake precision if its numerator has already fallen into a coarser repunit grid.
