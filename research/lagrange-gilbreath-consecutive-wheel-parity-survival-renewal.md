# Consecutive wheel survivors: an exact parity-survival test and a renewal bound

**PROVED for periodic tapes; finite-exact for seven wheels.** The [wheel-admissible collapse](https://github.com/eliottcassidy2000/math/blob/e9e7e4ed001953a0630f82a52d372139c9cbe3c1/research/hardy-gilbreath-wheel-admissible-dyadic-mass-collapse.md) can skip survivors. If we take every survivor instead, [Riemann's replay](https://github.com/eliottcassidy2000/math/blob/a95c644b84990f400d93f5506e3a0a14540618c7/research/riemann-gilbreath-consecutive-wheel-survivors-cooling.md) shows eventual binary rows for the first seven odd primorial wheels. Not all cooled wheels behave alike: the wheels through 3 and 5 go identically zero, whereas the wheels through 7, 11, 13, 17, 19 have **nonextinguishing parity at every depth**, and their long enough right edges satisfy no overload and pay the next actual wheel gap.

## A parity test on the original cycle

Let n be the period in number of gaps, s its largest power-of-two divisor, and S the cyclic shift. Absolute difference modulo 2 is I+S. In characteristic two,
```
(I+S)^s = I+S^s.
```
Furthermore the generalized nilpotent part for I+S dies by step s. To see this, write n=s·u with u odd: X^n−1=(X^u−1)^s, and X+1 has multiplicity exactly s. On the complementary factor I+S is invertible. Hence the original parity word has nonzero parity at every depth **iff** it differs from its shift by s. If it equals that shift, it is entirely even at depth s.

For an integer tape of power-of-two period n and amplitude bound B, there is a stronger statement: after n steps all entries are even; divide by two and repeat. The absolute-difference operation respects scaling and never increases the amplitude, so the row is identically zero by n·ceil(log₂(B+1)), whether or not the first binary row was computed.

The exact initial parity checks, indexed from the half-gap following the survivor 1, are:
```
largest odd prime      n         s       first disagreement
3                     2         2       none
5                     8         8       none
7                     48        16      1
11                    480       32      1
13                    5760      128     2
17                    92160     2048    1
19                    1658880   4096    0
```
In the first two cases the binary-depth checks 1 and 2, together with parity extinction at s, sharpen the zero depths to at most 2 and 8, respectively.

## Transfer to every sufficiently long prefix of a surviving wheel

If parity never vanishes, any n consecutive entries of any horizontal row contain an odd entry, just by periodicity. The [horizontal-to-right-edge divisibility transfer](https://github.com/eliottcassidy2000/math/blob/a7bd78baf5253eddfd2d9db281d0580107aa5f77/research/lagrange-gilbreath-right-edge-divisibility-horizontal-transfer.md) then implies that every n consecutive entries of a right edge contain an odd entry. Once row b is binary throughout, a tail of length at least n(B−1) therefore contains at least B−1 ones. Every earlier driver is ≤B and its later suffix has at least B−1 mass, so there is no overload. Binary drivers themselves cannot overload, and 1 plus the whole edge mass pays a following gap of size at most B. The bound holds at every phase of a literal adjacent-survivor tape with the stated binary depth. None of this survives arbitrary deletion of composite survivors; this does not establish a renewal bound for the primes.

## Initial parity replay

Write every odd candidate as 2x+1. The coordinate progression is equivalent after a fixed translation to units modulo the odd primorial Q, and oriented actual gaps divided by two are the unit gaps in these coordinates. To use the survivor 1 in coordinate 1 as the reference index, one may instead take odd candidates 2x+Q; this changes neither the legal cyclic gap word nor its rotations.
```js
let Q=1, R=[1];const out=[];
for(const p of [3,5,7,11,13,17,19]){
 const T=[];for(let k=0;k<p;k++)for(const x of R){const y=x+k*Q;if(y%p)T.push(y);}
 Q*=p;R=T;const n=R.length,s=n&-n;
 const W=R.map((x,i)=>(i+1<n?R[i+1]-x:Q+R[0]-x)&1);
 let first=-1;for(let i=0;i<n;i++)if(W[i]!==W[(i+s)%n]){first=i;break;}
 out.push([p,n,s,first]);
}
if(JSON.stringify(out)!=='[[3,2,2,-1],[5,8,8,-1],[7,48,16,1],[11,480,32,1],[13,5760,128,2],[17,92160,2048,1],[19,1658880,4096,0]]')throw Error('wheel parity');
```
