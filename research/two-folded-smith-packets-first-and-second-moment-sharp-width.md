# Two folded Smith packets with two fixed moments: the exact width frontier

Continue the [fixed-determinant frontier](https://github.com/eliottcassidy2000/math/blob/851ba13c131b1fcd134eced5dac2293199d90400/research/two-cyclic-smith-packets-fixed-determinant-threshold.md). Two integer rank-n exponent multisets in [0,E] are compared by their exact histograms modulo r and s, and now also by both the sum and the sum of squares of their exponents. Let 1≤r<s, g=gcd(r,s), and R=r/g. The first width permitting two distinct lists at some common values of both moments is
```
n ≤ 2:                                      no collision;
n = 3:                                      2s;
n ≥ 4 and r divides s:                      s+2;
n ≥ 4, r does not divide s, g≥2, n≥4R:       r+s−g+2;
all remaining cases n ≥ 4:                  r+s+1.
```
These are ambient ranks: adding common exponents is allowed. For example, on periods (4,6), ranks 3, 4–7 and ≥8 first collide at widths 12, 11 and 10, respectively. The low-rank step is not a consequence of the least possible polynomial degree alone.

## A matching proves the entire rank-three case

After removing common exponents, rank one or two is uniquely determined by its first and second moments, by Newton identities. In a nontrivial rank-three collision all three exponents remain on each side. Fold equality modulo s gives a perfect pairing within residue classes; every matched difference is a *nonzero* multiple of s since there are no shared exponents. The three differences sum to zero, so at least one has magnitude at least 2s. This proves the necessary width, regardless of the other fold. Conversely
```
(1−x^r)(1−x^s)(1−x^(s−r))
```
has width 2s and positive mass three: the two terms at exponent s cancel. Further coincidences such as s=2r may double terms on the same side but do not change that mass. It vanishes to order three at 1 and is divisible by both folding factors, giving the joint witness.

## The only delicate overlap is exactly at width r+s

Write F for the signed exponent polynomial, so the three moment requirements including rank correspond to a triple root at 1. If r divides s, F=(1−x^s)Q and Q must be divisible by (1−x)², giving width ≥s+2 and the candidate with Q=(1−x)² has positive mass at most four.

Otherwise write
```
F=LQ,    L=(1−x^s)(1+x^g+...+x^(r−g)).
```
The root of L at 1 is simple, so Q is again divisible by (1−x)². This gives the lower degree r+s−g+2. When deg Q<g the translates in the geometric sum are disjoint, as are the two oppositely signed blocks. The positive mass of F is then R||Q||₁≥4R: two distinct rank-one lists cannot match their first moment. If g≥2, Q=(1−x)² attains width r+s−g+2 with mass 4R, including the borderline g=2 where consecutive translates have terms of the same sign at their shared endpoint.

The remaining possibility for improving below width r+s+1 has deg Q=g. Put a=Q(0), b=[x^g]Q, and let I be the sum of absolute interior coefficients. The positive mass of F is exactly
```
R I + |a| + |b| + (R−1)|a+b|.
```
The two large blocks are still disjoint, and only the extreme coefficient overlap between neighboring small translates contributes the last term. If the endpoints do not have opposite signs this equals R||Q||₁≥4R. If they do have opposite signs, let h be the positive mass of Q. It cannot be two: cancelling both the first moment and opposite endpoints at distances 0,g would require the remaining positive site and negative site to differ by g, impossible when the endpoints have opposite signs and no common support. More explicitly, with a>0>b, a pair of rank-two spectra would be {0,i} and {j,g} with i≤g−1 and j≥1, so equality of sums is impossible. Also min(|a|,|b|)≤h−1, since concentrating the entire positive mass at 0, or the entire negative mass at g, again prevents first-moment equality. Hence the mass is
```
2Rh−2 min(|a|,|b|) ≥ 2(R−1)h+2 ≥ 4R
```
for R≥2 and h≥3. At g=1 the quotient cannot have its required double root when deg Q≤g. Finally (1−x^r)(1−x^s)(1−x) has width r+s+1 and mass at most four, so all remaining cases are attained. The proof applies to arbitrary integer multiplicities, not just distinct exponent lists.

## Small exhaustive check

The following checked 300 one-sided or two-sided boundary tests by enumerating nondecreasing exponent multisets and hashing both folded histograms and the two moments.

```js
function audit(){
const G=(a,b)=>b?G(b,a%b):a;
function theory(r,s,n){const g=G(r,s);if(n<=2)return Infinity;if(n===3)return 2*s;if(s%r===0)return s+2;return g>=2&&n>=4*r/g?r+s-g+2:r+s+1;}
function coll(r,s,n,W){
 const seen=new Set,Ar=new Uint8Array(r),As=new Uint8Array(s);let yes=false;
 function f(lo,k,m,u){if(yes)return;if(!k){const z=m+';'+u+';'+Array.from(Ar)+';'+Array.from(As);if(seen.has(z))yes=true;else seen.add(z);return;}
 for(let i=lo;i<=W&&!yes;i++){Ar[i%r]++;As[i%s]++;f(i,k-1,m+i,u+i*i);Ar[i%r]--;As[i%s]--;}}
 f(0,n,0,0);return yes;
}
let k=0;for(let r=1;r<=8;r++)for(let s=r+1;s<=12;s++)for(let n=2;n<=4;n++){let w=theory(r,s,n);if(n===2){if(coll(r,s,n,2*s+1))throw Error([r,s,n]);k++;}else{if(coll(r,s,n,w-1)||!coll(r,s,n,w))throw Error([r,s,n,w]);k+=2;}}
return k;
}
console.log(audit());
```

Archive routes: the [Collatz square-block stopping law](https://github.com/eliottcassidy2000/math/commit/4a0128203d8495ef978f5108711e88bb6026b17b) keeps a marked displacement separate from an equal square sum; the [Habiro duad squares](https://github.com/eliottcassidy2000/math/commit/0cc6e45eeb65c64a3e3fb896b61720fc42cafbe9) show why the first actual crossing can cost extra labels; the [Erdős–Straus antipodal matching](https://github.com/eliottcassidy2000/math/commit/9ae7b5150368660962c5d2e2d2bfe771e11751f2) motivates pairing actual sites within their folded fibers. This is a folded spectrum theorem with a retained quadratic moment, not an integral order classification or a width certificate on the Lean quotient.
