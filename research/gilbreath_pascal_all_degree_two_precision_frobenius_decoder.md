# Two ring precisions recover the ordered-triple Frobenius trace in every tame Pascal degree

[The quintic ring readout](https://github.com/eliottcassidy2000/math/blob/28a42ad0aa71beb68dfb0d27e7bfdc60d597bf66/research/gilbreath-quintic-p-square-third-collision-decodes-elliptic-trace.md) isolates an elliptic trace with a Hasse-sized remainder. The [all-degree monodromy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fe59e388c1570f1db7608e645459db96f2ac70b4/abstract-concepts/gilbreath-pascal-wheel-symmetric-monodromy.md) suggests a uniform version. Two precisions make the separation exact without a size inequality; at large residue fields one precision still suffices.

Let F(x)=x^(d−1)(x+1), d≥4, at p>d. Write q=p^f, and use the length-e unramified ring W_e(F_q) (for f=1 this is Z/p^eZ). Let M(e) count ordered equal-output triples, with repeats, over that ring. Set c=−(d−1)/d, and let K count the simple F_q roots above F(c). Let a be the Frobenius trace of the smooth projective curve parametrizing ordered distinct triples above one value. Define
```
g_i = gcd(i,q−1),
B = (g_d−1)(g_d−2) + g_(d−1)^2 − 1,
U_2 = M(2)/q   − 2q² − 8q − 2 + 3(g_(d−1)+g_d) + B,
U_3 = M(3)/q² − q⁴ − 7q² − 2q − 2 + 3(g_(d−1)+g_d) + B.
```
Then
```
U_2 = 3(q−2)K − a,      U_3 = 3(2q−3)K − a.
```
The difference gives K=(U_3−U_2)/(3(q−1)); either read then gives the signed trace. At q with (d−3)(d−4)√q < 3(q−2)/2, centering −U_2 modulo 3(q−2) already gives a. For d=5 this is the Bring elliptic quotient read. For d=6 the ordered-triple curve has genus three. Repeating over residue field extensions and using Newton identities recovers the full local numerator of this curve; an unramified ring with residue field F_(p^f) is not the field F_(p^(ef)).

## Branch accounting

The S_d monodromy of the atlas is transitive on ordered distinct triples, giving a geometrically connected cover of degree D=d(d−1)(d−2). Inertia over infinity and zero is a d-cycle and a (d−1)-cycle, respectively; on ordered triples their cycles have those same lengths since no nonidentity element fixes three letters. The transposition at F(c) fixes (d−2)(d−3)(d−4) ordered triples. Thus tame Riemann–Hurwitz gives genus (d−3)(d−4)/2.

At infinity one chooses the first ramified root as reference, so the next two leading ratios are distinct nonidentity dth roots of unity. There are (g_d−1)(g_d−2) rational normalized points there. The analogous all-small pattern at zero contributes (g_(d−1)−1)(g_(d−1)−2), while triples including the simple root −1 contribute 3(g_(d−1)−1): choose its slot and the ratio of the two remaining roots. These ratio descriptions follow from the local tame expansions, with no extra residue extension after choosing the ratios. Neither infinity nor zero contributes actual distinct affine triples.

Over F(c), triples using zero or one of the critical labels count just as affine distinct triples after inertia identifies the paired choices. Triples using both critical labels also survive in normalization: choose the position and identity of the simple companion, yielding exactly 3K extra points. Thus the number of affine distinct triples over F_q is q+1−a−B−3K. The pair statistic from the atlas is q+2−g_(d−1)−g_d; adding all partitions of an ordered triple into equal entries gives
```
M(1)=5q+7−3(g_(d−1)+g_d)−B−3K−a.
```

## Ring accounting

For b=q^(e−1), all simple source sheets supply a constant multiplicity on the b lifts of their output class. In a disk with S simple sheets and one critical sheet, let A_j sum the jth powers of the critical multiplicities over the b target lifts. Relative to multiplying the base moment by b, the correction is
```
(A_3−b)+3S(A_2−b).
```
The linear term cancels since A_1=b. At e=2 both critical source disks collapse to one target lift, giving A_j=q^j. At e=3 the disk at zero still collapses because d−1≥3, giving A_j=q^(2j). The disk at c is a unit times a square in a tame local source coordinate. Over the base target residue it has one fiber of size q and (q−1)/2 fibers of size 2q, so A_2=q²(2q−1), A_3=q³(4q−3). Substitute the two simple counts S=1,K into the corrections and combine with M(1); this gives both U identities. The constants therefore expose K from the change in precision even for small good primes in large polynomial degree.

The same lift identity at order j has corrections Σ_(l=2)^j binom(j,l) S^(j−l)(A_l−b). Once K is known, these let one remove the critical layers from higher ring moments and recover the finite-field fiber histogram by factorial inversion. No assertion about prime gaps follows.

## Replay

The code tests 108 prime/degree pairs, verifies the two identities by direct enumeration mod p, p² and p³, checks the genus bound on the decoded trace, and independently checks the degree-five trace with the elliptic equation. The algebraic-geometric argument, not the enumeration, establishes the cover interpretation in other degrees.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pow=(a,d,n)=>{let z=1;for(;d;d>>=1,a=a*a%n)if(d&1)z=z*a%n;return z;};
function hist(p,e,d){
 const n=p**e,H=new Int32Array(n);
 for(let x=0;x<n;x++)H[pow(x,d-1,n)*(x+1)%n]++;
 return [H.reduce((z,u)=>z+u**3,0),H];
}
let cases=0;
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43])for(let d=4;d<=Math.min(14,p-1);d++){
 const [m1,H]=hist(p,1,d),[m2]=hist(p,2,d),[m3]=hist(p,3,d);
 const c=(1-d)*pow(d,p-2,p)%p+p,cval=pow(c,d-1,p)*(c+1)%p,K=H[cval]-1;
 const g0=gcd(d-1,p-1),gi=gcd(d,p-1),B=g0*g0-1+(gi-1)*(gi-2);
 const a=5*p+7-3*(g0+gi)-B-3*K-m1;
 const U2=m2/p-2*p*p-8*p-2+3*(g0+gi)+B;
 const U3=m3/(p*p)-p**4-7*p*p-2*p-2+3*(g0+gi)+B;
 if(U2!==3*(p-2)*K-a||U3!==3*(2*p-3)*K-a)throw Error([p,d,a,K,U2,U3]);
 if(a*a>(d-3)**2*(d-4)**2*p)throw Error('Hasse');
 if(d===5){
  let tr=0;for(let x=0;x<p;x++){
   const v=(x**3+25*x*x+200*x+400)%p;tr-=v?(pow(v,(p-1)/2,p)===1?1:-1):0;
  }
  if(a!==tr)throw Error('quintic');
 }
 cases++;
}
console.log({cases});
```
