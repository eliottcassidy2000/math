# Sharp first alias for marked near-diagonal ratio banks

**Proved for the full ratio bank.** Fix A>0 and a large prime p. Keep every reduced positive fraction d/e with d,e≤Y and `|d−e|≤e/(1+log e)^A`; logs here are natural. The first Y for which two different fractions have the same reduction modulo p is

    (1+o(1)) √(p/2) · (log p/2)^(A/2).

If the bank is restricted to ratios ≥1 (or to ratios ≤1), the threshold instead is `(1+o(1))√p·(log p/2)^(A/2)`. Here `log p/2` means one-half of log p, not log(p/2). These sharp constants concern the full near-diagonal geometry, not whether the first collision occurs in a sparser squarefree or cell-matching coefficient support.

This follows the [short-cell determinant subtraction](https://app.slack.com/archives/C0CR5PHT4LR/p1797017245620199) and uses the same signed two-by-two mark as the [operation tetrahedron](nemenyi_operation_triangle_quaternion_rank_one_fermat_returns_20261211.md): reduction can kill a determinant before its underlying four-slot data becomes rank one.

## Lower bounds

Set `D(x)=x/(1+log x)^A`. It is eventually increasing and becomes unbounded, so `max_(1≤x≤Y)D(x)=D(Y)` for sufficiently large Y. For a pair write `u=d−e,v=f−g`. Its cross determinant is `dg−fe=ug−ve`, of magnitude ≤2Y D(Y), and on either one-sided bank the two terms being subtracted have the same sign, so the bound is Y D(Y). A collision modulo p requires a nonzero multiple of p. At `Y=(1−ε)√(p/c)·(log p/2)^(A/2)` with c=2 or c=1, the corresponding bound is `((1−ε)^2+o(1))p`. Here log Y∼(log p)/2 and all candidate denominators are less than p. Let ε decrease to zero.

## Opposite sides: hit determinant p, not just some multiple

Let `R=√(p/2)·(log p/2)^(A/2)` and fix H=(1+ε)R. Choose `a=floor(p/(2H)), b=a+1`. Solve

    a g + b e = p

by choosing `e≡p mod a` within a of `p/(a+b)` and setting `g=(p−b e)/a`. Then e,g∼H because their additive errors in this choice are O(a)=o(H). Both a and b are `(1+o(1))p/(2H)`. The ratios are `(e+a)/e` and `(g−b)/g`, with cross determinant exactly p. Both are reduced: a common divisor of (a,e) or (b,g) divides p and the entries are below p. They meet the width conditions because the relative shifts are `(1+o(1))p/(2H²)`, smaller than `(1+log H)^(-A)` by a fixed factor asymptotic to `(1+ε)^(-2)`. The maximum of the four integers is (1+o(1))H. Since ε>0 is arbitrary, this gives the matching upper bound.

## One side: one of the two shifts can be just one

Now use `R=√p·(log p/2)^(A/2)`, H=(1+ε)R, and `a=floor(p/H)`. Choose g nearest to `p/(a−1)` and put `e=a g−p`. Then `g∼H` and `e−g=(a−1)g−p=O(a)=o(H)`. Take ratios `(e+a)/e` and `(g+1)/g`. Their cross determinant is p, and both fractions are reduced: for the first, gcd(a,e) divides p; for the second the shift is 1. The first width constraint holds by the same fixed slack, while the second is immediate since g/(1+log g)^A grows. Both ratios are above 1. To put both below 1, invert them; the swap preserves heights and reduction, and the width remains valid because the change is a relative 1+o(1) while the construction has fixed slack. This completes the one-sided bound.

## Replay

Make 192 finite witnesses for two banks of 12 primes, at four values of A, in both the two-sided and the one-sided settings. For a stable finite-scale replay, use H=1.3 times the numerical solution of `cW²/(1+log W)^A=p`. The integer determinant and gcd tests are exact. The width checks have slack and use floating point, and do not replace the limiting proof.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function mod(a,p){return (a%p+p)%p}
function prime(p){
 if(p%2n===0n)return false;
 for(let d=3n;d*d<=p;d+=2n)if(p%d===0n)return false;
 return true;
}
function collision(p,A,both){
 let low=Math.sqrt(Number(p)/(both?2:1)),high=Number(p);
 for(let i=0;i<60;i++){const mid=(low+high)/2;
  if((both?2:1)*mid*mid/(1+Math.log(mid))**A<Number(p))low=mid;else high=mid;
 }
 const W=high,H=1.3*W;
 let a,b,e,g;
 if(both){
  a=BigInt(Math.floor(Number(p)/(2*H))); b=a+1n;
  const E=BigInt(Math.round(Number(p)/Number(a+b)));
  e=E+mod(p-E,a);g=(p-b*e)/a;
 }else{
  a=BigInt(Math.floor(Number(p)/H));b=1n;
  g=(p+(a-1n)/2n)/(a-1n);e=a*g-p;
 }
 const f=both?g-b:g+b,d=e+a;
 if(d*g-f*e!==p||gcd(d,e)!==1n||gcd(f,g)!==1n)throw Error("congruence");
 for(const [x,y] of [[d,e],[f,g]]){
  if(x<1n||y<1n||x>=p||y>=p||
     Number(x>y?x-y:y-x)*(1+Math.log(Number(y)))**A>Number(y))throw Error("width");
 }
 return Math.max(Number(d),Number(e),Number(f),Number(g))/W;
}
let checked=0, maxima=[0,0];
for(let p0 of [1000000007n,1000000000039n]){
 let p=p0,found=0;
 while(found<12){
  if(prime(p)){
   for(const A of [.5,1,2,3])for(const both of [true,false]){
    const r=collision(p,A,both),i=+!both;
    maxima[i]=Math.max(maxima[i],r);checked++;
   }
   found++;
  }
  p+=2n;
 }
}
console.log({checked,maxima});
```
