# A shared theta cuff forces early spectral separation, and one active cuff test resolves it

[Common spectra and first shared-cuff collision](https://github.com/eliottcassidy2000/math/commit/9e894846fc3912e109ea953f789436c4f5f9409c) · [Fixed shortest and rank-one linked shifts](https://github.com/eliottcassidy2000/math/commit/58bd143224ce0b6775f90081dc01476b27f8619f) · [Atlas: pointed sign genus](https://github.com/eliottcassidy2000/abstract-structures/commit/58ab18fbda82de91300bee5d291f904976ab9482).

For theta polarization collisions with common determinant, marked shortest length a, and a common numerical cuff, the first differing squared lattice norm always lies strictly below 5a/4. The constant 5/4 is sharp. Without the common cuff constraint, initial spectra can instead agree for arbitrarily long. Also, the common cuff has different roles in the two graphs. Increasing that specific cuff detects the difference by looking only at the new shortest length.

## All such pairs

Write the two reduced theta matrices as [[a,b],[b,c]] and [[a,x],[x,e]], with 0<b<x≤a/2, c,e≥a. If b=x then equal determinant forces equal matrices, so all distinct pairs can be ordered this way. The marked local comparison requires x≡±b modulo every prime-power divisor of a; put delta=(x²−b²)/a, so e=c+delta. The cuff lists are
```
(b,a−b,c−b) and (x,a−x,e−x).
```
The two short-edge pairs have no entry in common. The first long edge c−b is larger than either short edge of the second graph. The second long edge e−x is larger than b. The two long edges are distinct, since their difference is (x−b)(1−(x+b)/a)>0 with the first being larger. Therefore the only possible common cuff is a−b=e−x. This forces
```
e = a+x−b,
c = a + (x−b)(a−x−b)/a,
D = a² + a(x−b) − x².
```
Conversely every positive integral (a,b,x) satisfying the displayed inequalities and local sign tests gives a collision at this unique determinant, with both c,e strictly greater than a. Thus the shortest vector is unique up to sign in both. Their cuff lists share exactly one length, on an edge of the shortest cycle in the first and on the longest edge in the second. Longer linked perturbations along one *abstract coordinate direction* need not model a perturbation of the same physical cuff.

## Sharp spectral cap and active cuff test

In either form all non-axial vectors have norm at least its second successive minimum. Those two minima are c and e, so the first differing vector count is at c. Maximizing the concave quadratic in x gives
```
c ≤ a+(a−2b)²/(4a) ≤ 5a/4−1+1/a < 5a/4.
```
In particular the next axial length 4a cannot be reached before the spectra differ. The second minimum e is less than 3a/2. For a=4n with n odd, take b=1,x=2n−1. Modulo 4 the sign is positive and at every odd prime power dividing n it is negative. For n≥3 this realizes c=5n−1, e=6n−2 and attains the integer upper bound on c for that a. The ratio c/a tends to 5/4. For n=3 the pair is the determinant-167 example.

Now increase the common cuff length by any positive amount. In the first graph it lies on the unique shortest cycle, so the previous minimum increases, and no other integral norm can decrease (the Gram increment is positive semidefinite). The new minimum is strictly greater than a. In the second graph that cuff lies outside the shortest cycle, which remains a shortest vector of norm a. This one active perturbation distinguishes every ambiguous pair with a shared numerical cuff, without requiring the second minimum as a static input.

Replay: 877 locally signed cross-term pairs through a=130 and 999 exact extremal-family parameter checks.
```js
let pairs=0,detPairs=0;
for(let a=2;a<=130;a++){
 let qs=[],N=a;
 for(let p=2;p<=N;p++)if(N%p===0){let q=1;while(N%p===0){N/=p;q*=p;}qs.push(q);}
 for(let b=1;2*b<=a;b++)for(let x=b+1;2*x<=a;x++){
   if(!qs.every(q=>(x-b)%q===0||(x+b)%q===0))continue;
   pairs++;
   const k=a-b,delta=(x*x-b*b)/a,z=k+x-b-delta,C=z+b;
   if(delta%1||C<a||4*C>=5*a||2*(C+delta)>=3*a)throw Error('formula bounds');
   let actual=[];
   for(let c=a;c<=2*a;c++){
    const e=c+delta,left=[b,a-b,c-b],right=[x,a-x,e-x];
    if(left.some(t=>right.includes(t)))actual.push(c);
   }
   if(actual.length!==1||actual[0]!==C)throw Error('collision');
   detPairs++;
 }
}
for(let n=3;n<=1999;n+=2){
 const a=4*n,x=2*n-1,c=a+x-1-(x*x-1)/a;
 if(c!==5*n-1||c!==Math.floor(a+(a-2)**2/(4*a)))throw Error('sharpness');
}
console.log(pairs,detPairs,999);
```
