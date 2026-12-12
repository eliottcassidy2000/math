# The diagonal clock survives a +24 shift, and the next negative badge is −242

2026-12-12. In the [globally classified diagonal family](https://github.com/eliottcassidy2000/math/blob/ef6044a5b560c97330f18dca3cbedb31ab418c19/05-knowledge/results/riemann_diagonal_cube_clock_global_two_solutions_via_log2_gap_20261212.md), shift the final coefficient only *after* choosing the diagonal slope c:
```
2^(cX+1) = (cX+1)^Y + (c+D)·2^X,
c,X,Y positive, D even, |D|≤10,000.
```
The even-shift condition preserves the parity of the original coefficient. **The complete list is**
```
c    X    Y       D
1    1    1       0
3    3    3       0
5    1    1      24
1    5    5    −242
9    1    1     498
13   1    1    8172
```
Thus +24 is the nearest nonzero shift when the slope is free, unlike the much larger gap when c is fixed at 3. The same 24 that was the remainder of 1024 is the new *shift* in 64=6+(5+24)·2. Neither +100 nor −100 works for any c in this deformation.

The first negative shift is exactly −(3⁵−1): for c=1 and X=Y=5, division by 2⁵ gives the identity 2=3⁵+1−242. This is the complement of the 242 nonzero ternary Golay syndrome addresses at the level of the integer count only. It gives no correspondence with the binary/decimal action of size 242 or the ternary field multiplication.

## Cut off every large valuation rail uniformly in D

Even c is impossible by parity. For odd c≥3 put a=v₂(cX+1), q=ca, N=2^q, h=cX+1−N. Then X=aY and a,Y are odd. Removing the dyadic factors gives
```
(1+h/N)^Y = 2 − (c+D)/2^r,   r=(c−1)X.
```
If q≥128 then r≥(2/3)q, so |c+D|<2^r. The normalized target lies in (1,3), which forces h>0. Bernoulli then forces h<2q, since Y=(N+h−1)/q≥N/q. In particular Y≥2, so r≥q. Applying the same real log inequalities gives
```
|h/q − log 2| < (5q+10,000)/2^q.
```
The normalized left log differs from h/q by at most 4q/N; the right log differs from log 2 by less than (c+10,000)/N, using |log(1±z)|<2z for 0≤z<1/2.

The [explicit positive-integral lower bound](https://github.com/eliottcassidy2000/math/blob/ef6044a5b560c97330f18dca3cbedb31ab418c19/05-knowledge/results/riemann_diagonal_cube_clock_global_two_solutions_via_log2_gap_20261212.md) is 2^(−12d−2), with d=ceil(log₂(2q)). For q≥128, 5q+10,000<2^(d+6) and q>13d+8. The latter holds at 128 and then at the smallest q=2^(d−2)+1 for each d≥9, by induction from d=9. The upper and lower bounds are incompatible. Thus **q≤127** for the whole signed window.

## Finite certificate

For c odd ≥3, check X≤64 directly with Y forced by valuation. For X>64 the target is again in (1,3), hence 0<h<2q and only two possible Y on each rail: Y₀=floor((N−1)/q)+1 and Y₀+1. To reject them use the certified rational bracket for log 2 and the sharper target tolerance (c+10,000)/J with J=2^min(r,q+128). This avoids ever constructing enormous powers of the odd part. All such large-X cases are excluded exactly.

For c=1 the equation is (X+1)^Y=(1−D)2^X. Thus X=aY and the odd part m of X+1 obeys m^Y=1−D≤10,001. If m=1, then D=0 and the same smallest-prime-divisor argument in the unperturbed proof gives X=Y=1. If m≥3 then the odd exponent Y is at most seven. For odd a≥3, 7a+1<3·2^a is incompatible with X+1≥3·2^a. Hence a=1 and the only nontrivial allowed X=Y is five (three and seven have higher valuation of X+1), giving D=−242.

```js
const ok=b=>{if(!b)throw Error("failed")};
const lo=6931471805599453094n,hi=lo+1n,K=10n**19n;
function bracket(){
 let s=0n,q=1n;
 for(let j=0;j<25;j++){
  const d=BigInt(2*j+1)*3n**BigInt(2*j+1);
  s=s*d+2n*q;q*=d;
 }
 const r=3n**51n;
 ok(s*K>lo*q);
 ok((s*r+3n*q)*K<hi*q*r);
}

function smallDefects(bound=100){
 const L=BigInt(bound),out=[],uncertain=[];
 for(let c=3n;c<=127n;c+=2n){
   for(let x=1n;x<=64n;x+=2n){
     let a=0n,b=c*x+1n;
     while(!(b&1n)){b>>=1n;a++;}
     if(x%a)continue;
     const y=x/a,D=(1n<<((c-1n)*x+1n))-b**y-c;
     if(D>=-L&&D<=L)out.push([c,x,y,D].map(String));
   }
   for(let a=1n,aMax=127n/c;a<=aMax;a+=2n){
     const q=c*a,N=1n<<q,Y0=(N-1n)/q+1n;
     for(const Y of [Y0,Y0+1n]){
       const X=a*Y,h=q*Y+1n-N;
       if(X<=64n||!(Y&1n)||h<=0n||h>=2n*q||((N+h)%(1n<<(a+1n)))!==(1n<<a))continue;
       const C=c+L;
       const r=(c-1n)*X,J=1n<<(r<q+128n?r:q+128n);
       if(h*(2n*N-h)*K*J >= 2n*q*N*(hi*J+C*K))continue;
       if(h*(N+h-1n)*K*J <= q*N*(lo*J-C*K))continue;
       uncertain.push([c,a,X,h].map(String));
     }
   }
 }
 return {out,uncertain};
}
bracket();
const audit=smallDefects(10000);
ok(!audit.uncertain.length);
ok(JSON.stringify(audit.out)===JSON.stringify([
 ["3","3","3","0"],["5","1","1","24"],
 ["9","1","1","498"],["13","1","1","8172"]
]));
console.log(audit);
```
