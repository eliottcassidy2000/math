# Exact small odd Pollock exchange caps from Hadamard spans

Use [Euler's odd three-axis dictionary](https://github.com/eliottcassidy2000/math/blob/d77039145cdbfa614916435dea0b80fd284cc540/research/euler-pollock-odd-four-slot-hadamard-prime-obstruction.md) and [Lagrange's unit-cap result](https://github.com/eliottcassidy2000/math/blob/6c98d74602dc1513f7d8cb3cda3d44d9447ddaa5/research/lagrange-pollock-odd-common-axis-spectrum-and-unit-cap.md). The least possible largest positive index for an odd exchange can be computed from the two marked triples **without enumerating translations**. The following are exact optima, not just witness sizes.

```
tetrahedral change     least index cap    two witnessing four-tuples
1                      271                 (14,20,134,270) ; (1,37,129,271)
3                      155                 (16,26,108,148) ; (1,57,85,155)
5                      183                 (6,38,80,182) ; (1,55,67,183)
7                      115                 (8,28,80,110) ; (1,49,61,115)
9                      61                  (4,10,40,60) ; (1,15,37,61)
11                     85                  (4,18,48,84) ; (1,25,43,85)
13                     361                 (6,68,168,360) ; (1,79,161,361)
23                     127                 (12,24,84,122) ; (1,53,61,127)
25                     79                  (6,18,54,76) ; (1,31,43,79)
29                     367                 (10,54,144,366) ; (1,73,133,367)
49                     105                 (8,14,52,104) ; (1,27,45,105)
121                    85                  (8,12,42,84) ; (1,29,31,85)
169                    41                  (4,10,28,40) ; (1,17,23,41)
289                    243                 (8,42,98,242) ; (1,61,85,243)
```

In particular 13 needs cap 361 and 29 needs 367, but the prime-square correction 169 needs only 41. Corrections 17, 19, 31, 37 and 41 do **not** occur under cap 400. That is a bounded exclusion only, not a claim of a gap in the unbounded exchange spectrum. Octahedral differences are exactly four times these values at the same cap because O(n)=4T(n)−2n²−n.

## Exact cap computation

Let 0<a<b<c be the three distinct absolute odd axes. Up to permuting the four slots, a positive product sign gives doubled offsets
```
a+b+c, a−b−c, −a+b−c, −a−b+c
```
with extrema [a−b−c,a+b+c]. A negative product sign negates the entire multiset. In a pair of triples the union of the doubled offsets has extrema m,M, both odd. The least allowed doubled center is 2−m, yielding exact least cap 1+(M−m)/2. There is no further separate positivity or integrality constraint: all doubled offsets are odd and this center is odd.

The cap of a single triple is 1+b+c, so any cap-C exchange uses b+c<C. For two triples with equal squared norm and absolute products p,p', try the same product sign (correction |p−p'|/2) or opposite signs ((p+p')/2), including opposite signs on one triple. Reversing the sign of *both* triples only reflects the eight-slot union and leaves the exact cap unchanged. Thus one enumeration of sorted absolute triples, grouped by squared norm, suffices to prove both the minima and the exclusions. The code verifies the recorded tuples directly by their first, second and tetrahedral moments.

## An infinite non-common-axis family

The pattern can also produce an analytic family instead of a larger census. Let u=(2x,2y,−2x−2y), v=(1,1,1) for integers 2≤x<y. Since u·v=0, u+v and u−v have the same squared norm. Both have odd coordinates and distinct absolute coordinates. Taking their product half-difference gives, up to orientation,
```
4(x²+xy+y²)−1.
```
At (x,y)=(3,6) this is the prime 251, from signed triples (7,13,−17) and (5,11,−19) of squared norm 507. The construction does not say that infinitely many values are prime. Its quadratic kernel is the usual hexagonal norm. The [half-lattice axis chart](https://github.com/eliottcassidy2000/abstract-structures/blob/a00f92fb58443bf07e512204cf7fc26a5d6a0a2c/concepts/curvature-and-duality/pollock-half-lattice-pythagorean-correction-spectrum.md) clarifies why leaving a common axis matters. The [even-spectrum two-pair move](https://github.com/eliottcassidy2000/math/blob/40470bfa6e934a54a739118b31ac0e960044b7b4/research/hadamard-pollock-four-slot-even-spectrum-and-parity-law.md) fixes the lower moments but uses a complementary parity route. These are exchanges, not representations covering either Pollock conjecture.

```js
function scan(C,goal){
 const best=new Map(), B=new Map();
 const off=(a,b,c,s)=>s===1?[a-b-c,a+b+c]:[-a-b-c,-a+b+c];
 function consider(d,u,v,s){
   if(d<=0||d>goal||!(d&1))return;
   const [a,b,c]=u,[e,f,g]=v, [m,M]=off(a,b,c,1),[n,N]=off(e,f,g,s);
   const cap=1+(Math.max(M,N)-Math.min(m,n))/2;
   if(cap>C||best.has(d)&&best.get(d).cap<=cap)return;
   const center2=2-Math.min(m,n);
   const four=(a,b,c,s)=>[a+b+c,a-b-c,-a+b-c,-a-b+c].map(x=>(center2+s*x)/2).sort((a,b)=>a-b);
   best.set(d,{d,cap,u,v,s,tu:four(a,b,c,1),tv:four(e,f,g,s)});
 }
 for(let c=5;c<C;c+=2)for(let b=3;b<c&&b+c<C;b+=2)for(let a=1;a<b;a+=2){
   let n=a*a+b*b+c*c,p=a*b*c,u=[a,b,c],q=B.get(n);
   if(!q)B.set(n,q=[]);
   for(const [v,s] of q){consider(Math.abs(p-s)/2,u,v,1);consider((p+s)/2,u,v,-1);}
   consider(p,u,u,-1);q.push([u,p]);
 }
 return [...best.values()].sort((a,b)=>a.d-b.d);
}
const B=new Map(scan(400,400).map(x=>[x.d,x]));
const expected=[[1,271],[3,155],[5,183],[7,115],[9,61],[11,85],[13,361],[23,127],[25,79],[29,367],[49,105],[121,85],[169,41],[289,243]];
const S=(xs,k)=>xs.reduce((a,b)=>a+b**k,0);
const T=xs=>xs.reduce((a,b)=>a+b*(b+1)*(b+2)/6,0);
for(const [d,c] of expected){
 const q=B.get(d);
 if(!q || q.cap!==c || Math.max(...q.tu,...q.tv)!==c||
    [q.tu,q.tv].some(x=>x.length!==new Set(x).size||x[0]<=0)||
    S(q.tu,1)!==S(q.tv,1)||S(q.tu,2)!==S(q.tv,2)||Math.abs(T(q.tu)-T(q.tv))!==d)
  throw Error(d);
}
if([17,19,31,37,41].some(x=>B.has(x)))throw Error("bounded exclusions");
```
