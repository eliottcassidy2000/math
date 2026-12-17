# Four-site quartic apex: an exact real ambiguity, but no cross-stencil or zero-linear rational ambiguity

[Shannon's marked quartic theorem](https://github.com/eliottcassidy2000/math/blob/20e53930fc6d99404e62a8ada1c5295cf2a70acc/research/gilbreath-four-site-four-moments-and-origin-sign.md) leaves opposite-origin signs as the only possibility. We prove three sharper statements. There is an actual strict-chamber **real** ambiguity through the fourth moment. Cross-stencil ambiguities are impossible even over the reals. Over the rationals there is also no ambiguity with vanishing linear moment, so any rational or integer counterexample has two alternating stencils, opposite origin signs, and nonzero linear moment.

## 1. Explicit real collision

Write the alternating raw measure on (0,a,b,c) as (−1,3,−3,1), and choose its final sign by the first nonzero moment. Put h=√(2/3). The two shapes
```
(0,1−h,2−h,3),     (0,1+h,2+h,3)
```
have strictly increasing and strictly decreasing positive gaps, respectively. Their raw linear moments vanish, and their signs normalize oppositely because their quadratic moments have opposite signs. After normalization the first four moments of both are (0,6h,27h,92h). Their fifth moments are 285h+10/3 and 285h−10/3. Thus four ordinary real moments really do lose the origin bit. The example does not give an integer collision.

## 2. Cross-stencil exclusion by signed variation

Only opposite origin signs need consideration, by Shannon’s same-sign theorem. Use raw alternating weights (−1,3,−3,1) on (0,a,b,c) and raw symmetric weights (1,−1,−1,1) on (0,u,v,w); opposite normalized origin signs mean their raw moments must be equal. Their difference has two negative units at zero, then negative mass only at b and w; its remaining nonzero masses are positive. If w>c, it begins and ends negative, with at most three negative blocks, so it has at most four sign changes; if w=c the outer masses cancel and the count is smaller still. A nonzero signed vector annihilating all polynomials of degree ≤4 must have at least five sign changes: put one real root in each gap where its sign changes, and choose the overall sign so the resulting product has positive pairing. Thus a collision would require w<c.

Normalize the positive middle alternating gap b−a to 1. Let d=a and f=c−b, so c=d+1+f, s=a+b=2d+1 and t=c−3. The raw alternating moments through three are t, k₂=c²−3s and k₃=c³−(3/4)(3s²+1). The symmetric inversion formula gives D=t²+k₂=2(w−u)(w−v)>0 and, with y=w−c,
```
D y = 4−6(d−1)²,
u+v = 3+y,
2uv = 2(3−c)y+6(1−d),
(v−u)² = y²+(4c−6)y+12d−3.
```
These follow by substituting the first three moments in 3Dw=2k₃+t³+3t k₂ and using u²+v²=w²−k₂. The alternating chamber forces weak monotonicity of d,1,f.

- Increasing gaps: d≤1≤f and c>2. If y≤0, then d≤1−√(2/3)<1/4. Since both u,v<w, 3+y<2(c+y), hence y>3−2c. It follows that y(4c−6+y)≤0, while 12d−3<0. The square (v−u)² would be negative.
- Decreasing gaps: d≥1≥f and c≤d+2. If y≤0 and c≤3, the expression for uv is nonpositive. If c>3, the positive sum u+v forces y>−3, giving uv<3(c−3)+3(1−d)≤0.

Both cases contradict w<c. This proof treats the whole real chamber, including boundary ties allowed by the monotone-gap stencil.

## 3. The rational zero-linear boundary

Now both stencils must alternate and the normalization signs must differ. If their raw linear moments vanish, scale the first middle gap to one and put the second equal to z>0. With x measuring how far the first gap lies below the first middle gap, the first shape has gaps (1−x,1,1+x). Setting the sum of raw quadratic moments to zero forces the second shape's relative departure to be −x/z² (its gaps are z times (1+x/z²,1,1−x/z²)). This does not assume they are reflections. Equality of normalized third and fourth moments gives the two integer polynomials
```
A(x)= 2z(1+z³)+9z(1−z)x−3(z+1)x² = 0;
B(x)= 3z²(1+z⁴)+7z²(1−z²)x−9z²x²+(z²−1)x³ = 0.
```
For example these follow from the raw moments of (1−x,1,1+x) at degrees 2,3,4: 6x, 6+27x−9x², and 36+84x−54x²+12x³. The x-resultant, up to sign, is z³(z−1)²(z+1) times the palindromic polynomial with ascending coefficients
```
8, 83, 60, −981, 1038, −366, 1038, −981, 60, 83, 8.
```
This follows by expanding the five-by-five Sylvester determinant of the displayed quadratic and cubic. A positive rational root of the last factor must be among 1,2,4,8 or their reciprocals. Its values at 1,2,4,8 are 50,4374,22087124,18943199136, and by reciprocity none vanish at the reciprocals either. Hence z=1 is forced over the rationals. A then gives x²=2/3, impossible for rational x. At z=1 this is precisely the real mirror pair above.

## Archive transfers

- [Catalan signed-class and lobe elimination](https://github.com/eliottcassidy2000/math/commit/20e53930fc6d99404e62a8ada1c5295cf2a70acc) supplied the marked Stencil distinction; here the signed variation gives a separate global real obstruction.
- [Square-peg four-edge mark](https://github.com/eliottcassidy2000/math/commit/77e85a3bd62cbe1c00122dd36747ad524cb7d032) is another case where discrete sign correlations identify admissible geometry only when the shared mark is retained.
- [Pell aspect frontiers](https://github.com/eliottcassidy2000/math/commit/b8ef0c36bb9c2d1ba6a67b27983a6fd0e526aab3) suggest separating a real quadratic orientation from its rational-lattice realizability; the resultant here certifies that distinction across the entire zero-linear boundary.

Nonzero-linear rational/integer alternating–alternating collisions remain open here. No prime realization is assumed.

## Two additional exact restrictions: middle gaps and the 3-adic fence

If the two middle gaps are equal, scale both to one. Put t equal to the first raw linear moment; the two terminal offsets must be c=3+t and c′=3−t. Let s=a+b, s′=a′+b′, u=t². Cancellation at degrees two and three gives
```
s+s′=6+2u/3,       s²+s′²=70/3+8u.
```
Thus s³+s′³=[3(s+s′)(s²+s′²)−(s+s′)³]/2. Inserting this into the sum of raw fourth moments simplifies it to
```
(3+t)^4+(3−t)^4 − (3/2)(s³+s′³+s+s′)
 = (2/9)u(u−9)².
```
Both terminal offsets are positive, so u<9 and fourth-moment cancellation forces t=0. Consequently any rational/integer collision must have **unequal middle gaps**, as well as nonzero linear moment.

For an integer candidate, cancellation at degree two implies c²+c′²≡0 mod 3, so 3 divides each terminal offset c,c′. Write e,e′ for the middle gaps. Linear cancellation gives c+c′=3(e+e′). Divide degree-three cancellation by 3 and reduce mod 3; since b³−a³≡b−a=e mod 3, this gives e+e′≡0 mod 3, and hence c+c′≡0 mod 9. Dividing degree-two cancellation by 3 gives e(a+b)+e′(a′+b′)≡0 mod 3. Thus either both middle gaps are multiples of 3, or the two middle endpoint pairs are swapped modulo 3. For consecutive-prime shapes these are extra named positional restrictions, not a standalone contradiction.

## A shared terminal offset also forces zero linear moment

There is a complementary real exclusion: if the two terminal offsets agree, then opposite-sign alternating quartic equality forces the middle gaps to agree. Scale the common endpoint to c=3, let middle gaps be e,f and middle endpoint sums be s,s′. At the first two degrees cancellation gives e+f=2 and e s+f s′=6. Write e=1+x, f=1−x, s=3+fy, s′=3−ey. Cubic cancellation is exactly
```
ef y²+x²=8/3.
```
For the fourth degree, use
```
e s³+f s′³ = 54+18ef y²−4x ef y³;
e³s+f³s′   =  6+18x²+4x ef y.
```
Their sum must be 108, so x ef y(1−y²)=0. Since ef=1−x²>0, the cubic equation forces |y|>1. Consequently x=0, e=f=1, and the linear moment is zero. Thus a nonzero-linear counterexample must change **both** the middle gap and the terminal offset; anchoring either one makes four moments sufficient over Q.

## Finite rational-height calibration for integral offsets

At integer terminal offsets at most 1,000, no quartic collision occurs. The all-height result reduces this scan to opposite-raw-sign alternating shapes with nonzero linear moment. For an integer collision both endpoints and raw linear moments are multiples of three as above. Bucket by |m₁|/3, collect the positive raw sign using the second and third moments as an exact key, and look up their negatives on the opposite side. The fixed-sign three-moment theorem ensures no ambiguity within a key. The scan examines 12,308,568 positive and 6,126,562 negative shapes before the join. Exactly 54 opposite cubic pairs survive; their fourth differences are all nonzero, with least absolute difference 86,400 units. This is an integer-offset search, not a bound on rationals with unbounded denominator.

```js
function scanFence(C){
 const B=3*C**3+1,F=2*C**3,A=2*C**2;let triples=0,positive=0,negative=0,min=Infinity,near=null;const hits=[];
 const key=(u,v)=>(u+A)*B+v+F;
 for(let K=1;K<=Math.floor(C/3)-1;K++){
  const map=new Map();
  for(let e=1;3*(e+K)<=C;e++){
   const c=3*(e+K),c2=c*c,c3=c2*c;
   for(let a=1;a+e<c;a++){
    const b=a+e,f=c-b;if((e-a)*(f-e)<0)continue;++positive;
    const k=c2-3*e*(a+b),l=c3-3*e*(a*a+a*b+b*b);
    map.set(key(k,l),a*C*C+b*C+(c-1));
   }
  }
  for(let e=K+1;3*(e-K)<=C;e++){
   const c=3*(e-K),c2=c*c,c3=c2*c;
   for(let a=1;a+e<c;a++){
    const b=a+e,f=c-b;if((e-a)*(f-e)<0)continue;++negative;
    const k=3*e*(a+b)-c2,l=3*e*(a*a+a*b+b*b)-c3;
    if(k> C*C||k< -2*C*C||l>C**3||l< -2*C**3)continue;
    const q=map.get(key(k,l));if(q===undefined)continue;
    const u=Math.floor(q/(C*C)),v=Math.floor(q/C)%C,w=q%C+1;
    const h=c**4+w**4+3*(a**4+u**4-b**4-v**4);triples++;
    if(!h)hits.push([[a,b,c],[u,v,w]]);
    else if(Math.abs(h)<min){min=Math.abs(h);near={K,first:[a,b,c],second:[u,v,w],h};}
   }
  }
 }
 return {C,positive,negative,triples,hits,min,near};
}
const Z=scanFence(1000);
if(Z.triples!==54||Z.hits.length||Z.min!==86400)throw Error("census");
console.log(Z);
```
The packed nonnegative key is below 2^53 at C=1000 by the stated moment box (use sparse pair keys for larger C).
