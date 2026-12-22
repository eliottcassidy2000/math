# Primitive square anchors separate finite and Haar powerful moments

2026-12-22. Complement to [negative-square reciprocal phase](https://github.com/eliottcassidy2000/math/blob/53ef342d58a162fb556a1ee6ec39862be13af9a0/research/euclid-erdos-reciprocal-negative-face-phase-early-anchor.md) and Littlewood's one-anchor jump. This is a new carrier with negligible Haar attraction.

**Theorem.** Fix n>=4 and integer r>=1. There is a primitive (gcd one) n-site offset family of span X and horizon Y=Theta(X^(2r/(r+1))) such that its normalized limiting Haar moment A_n=X^o(1), but its actual full-weight finite product mean is >=c_n X^(r(n-2)/(r+1)). At n=5,r=2 this is a lower mean of order at least X² at horizon X^(4/3), despite subpower Haar. No uniform upper for the finite mean or pointwise consecutive-block result is asserted.

## Physical square anchor
Choose prime q>2n+3, t=q^r+1. Take ordinary roots f_i=t+iq for i=0,...,n-2, plus f_*=t+1. Offsets x_i=f_i²-t² include zero; x_*=2t+1. Their span X=(t+(n-2)q)²-t²=Theta(q^(r+1)), also for r=1. Set Y=t². The gcd of the first two nonzero ordinary offsets is q*gcd(2t+q,2q)=q (q odd, t=1 modq). The extra offset is 3 modq, hence the total gcd is exactly one.

At z=Y every shifted integer is the square f_i². For the critical weight W(v)=product_{p:v_p(v)>=2}p^(v_p(v)/2), W(f_i²)=f_i exactly. This single summand gives
```
(1/Y) sum_(1<=z<=Y) product_i W(z+x_i)
 >= product_i f_i / t² >= t^(n-2)
 = Omega(X^(r(n-2)/(r+1))).
```
All shifted integers are <=Y+X=O_n(Y). Since W(v)<=sqrt(v), no single row can contribute more than O_n(Y^(n/2-1)) to the mean. This construction reaches that power.

## Fixed triple gcd obstruction to large Haar
View q as a polynomial variable u over Q. The ordinary pair differences are (i-j)u [2u^r+2+(i+j)u]. The two differences from an ordinary triple anchor, divided by u, are coprime polynomials: the two bracket polynomials differ by a nonzero multiple of u and each has constant term 2. By an integral Bezout combination, the gcd of their integer evaluations divides a fixed nonzero integer after division by q. At the variable prime q all ordinary pair valuations are exactly one, and the extra square is 4 modulo q rather than 1.

For a mixed triple (two ordinary roots i,j and the extra root), a common complex zero of its two difference polynomials means all three squares coincide. At u=0 the ordinary squares equal 1, the extra square 4. At u≠0 we must have f_i=-f_j. Then f_i=(i-j)u/2 and f_*=1-(i+j)u/2. Equality f_*=±f_i forces 1=iu or 1=ju. A possible u must be positive real; that contradicts 2u^r+2+(i+j)u=0. Thus these difference polynomials are coprime as well, and their evaluated gcd divides another fixed nonzero integer.

Outside a fixed finite exceptional prime set and q no triple agrees mod p. At q no pair agrees mod p²; all nontrivial weight supports disjoint. At fixed exceptional primes every triple depth is bounded by the fixed gcd constants. Let K_p be the maximum pair valuation at p, and c_j the number of coordinates within a depth-j ball along a p-adic path. Shells at maximal depth k have measure at most n p^-k, and overestimated exponent sum_(j<=k)(c_j/2-1). Only boundedly many levels at fixed exceptional primes can have c_j>=3; none at the other primes p≠q. Beyond K_p only one coordinate continues, giving geometric decay. Consequently J_p<=C_n(1+K_p) for p≠q outside the fixed set, with a fixed extra constant on that finite set. At q the exact disjoint-support factor J_q/M_q^n<=1 applies. For all primes outside the discriminant the same normalized bound applies. With Δ the product of six (or all binom(n,2)) positive differences, the upper product is <=C_(n,r) τ(Δ)^O(n)=X^o(1) by the divisor bound and Δ<=X^binom(n,2). The lower universal product is positive since J_p>=1+n(M_p-1) and the normalized factors are 1+O_n(p^-2). Thus A_n=X^o(1).

This is an explicit obstruction to a uniform finite-to-Haar transfer of the untruncated full moments at these polynomial horizons. It does not contradict truncated transfer, offset averages, or other regimes.

## Archived connections
- [Two-contact marked square-sum graphs](https://github.com/eliottcassidy2000/math/commit/08574ea9557510a2f18b1c20d2226fbe9dc812db) distinguishes local square marks from physical integer gluing. Here actual square roots and an extra root force the anchor and gcd exactly.
- [Exact cubic resultant and excluded prime](https://github.com/eliottcassidy2000/math/commit/85441534cf47c31815f9a0d524a190f511486785) supplies the fixed exceptional-prime blocker mechanism.
- [Exponent-pair short-window powerful outliers](https://github.com/eliottcassidy2000/math/commit/ad43f1df4ad0e5b2bb9603d1a8c4bff620a65d5b) separates the exceptional tall arithmetic term from the typical window count.

315 integer fixtures and 13,355 triple checks (ordinary gcd after division by q <=35, mixed <=13203 in this panel; the proof uses resultants, not these empirical maxima). Exact replay:
```js
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}let cases=0,triples=0,ordinaryMax=0n,mixedMax=0n,fixture;
for(let n=4;n<=10;n++)for(let r=1;r<=5;r++)for(let q of [13n,17n,19n,23n,29n,31n,37n,41n,43n,47n]){
 if(q<=2*n)continue;
 const t=q**BigInt(r)+1n,Y=t*t,roots=[...Array.from({length:n-1},(_,i)=>t+BigInt(i)*q),t+1n],xs=roots.map(x=>x*x-Y),X=xs.reduce((a,b)=>a>b?a:b);
 if(xs.reduce(gcd)!==1n)throw Error("primitive");
 let G=1n;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let l=j+1;l<n;l++){
  let g=gcd(xs[j]-xs[i],xs[l]-xs[i]);
  if(l<n-1){if(g%q!==0n||g%(q*q)===0n&&q>2*n)throw Error("ordinary depth");g/=q;ordinaryMax=g>ordinaryMax?g:ordinaryMax}
  else{if(g%q===0n)throw Error("mixed depth");mixedMax=g>mixedMax?g:mixedMax}
  triples++;
 }
 let product=roots.reduce((a,b)=>a*b,1n);
 if(product< t**BigInt(n))throw Error("anchor");
 if(n===5&&r===2&&q===13n)fixture={q:String(q),t:String(t),Xs:xs.map(String),X:String(X),Y:String(Y),product:String(product),meanFloor:String(product/Y)};
 cases++;
}return {cases,triples,ordinaryMax:String(ordinaryMax),mixedMax:String(mixedMax),fixture};
```
