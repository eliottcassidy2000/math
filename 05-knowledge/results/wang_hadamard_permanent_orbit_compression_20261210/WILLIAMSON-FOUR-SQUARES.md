# Williamson nonvanishing beyond the ternary order class

**Wang sector.** A four-block Williamson matrix of order 4m with
m=p^e an odd prime power has an exact four-row permanent test.
For m prime p≡2 mod 3, the integral test certifies every such
matrix at 686 of the 725 relevant primes through 12000, when
the constructions exist. Independently, every Turyn matrix
with q=3^(2s) and m=(q+1)/2 an odd prime power has permanent
**8 modulo p** in the quaternion convention. This covers
concrete constructions of order as large as
6,867,367,640,585,024,969,315,698,178,564 in the replay.
These orders are **8 mod 12**, where the general ternary test
is blind. The general Wang conjecture remains open.

The seminar's [local simplex test](https://app.slack.com/archives/C0CR5PHT4LR/p1796888194718049)
suggested separating a finite-field obstruction from the
much more restrictive integral data. Here the four integer row
sums give the second gate. The construction and block convention
are those of [Whiteman](https://doi.org/10.1017/S1446788700019327).

## The four-row test

Let A,B,C,D be the symmetric circulant Williamson blocks,
with row sums a,b,c,d. Simultaneous cyclic rotation of
each block acts with four free orbits on the rows and
columns of the whole matrix. When m=p^e it is a p-group.
The [orbit row-sum theorem](README.md) therefore gives

    per H ≡ per W (mod p),  W =
      [ a   b   c   d ]
      [−b   a  −d   c ]
      [−c   d   a  −b ]
      [−d  −c   b   a ].

The block norm law gives a²+b²+c²+d²=4m, and all four
integers are odd. Expanding the 24 permutations gives

    per W = 2(a⁴+b⁴+c⁴+d⁴)−(a²+b²+c²+d²)².

Thus the permanent residue is just twice the fourth-power
sum. The replay verifies the complete quartic symbolically.

## Exact local boundary and integral screen

For odd p≥5, consider the projective curve over F_p

    a²+b²+c²+d² = a⁴+b⁴+c⁴+d⁴ = 0.

For primitive row sums its points are exactly the abstract
blind residue patterns. The primes with **no projective
point** are exactly 5, 11, 23, 29, 47, 53, 83, 149.
At these primes every quotient with at least one row
sum prime to p is certified. With **all four sums units**,
the exact no-blind-pattern list is

    5,7,11,13,19,23,29,31,37,43,47,53,61,67,79,83,109,149,151,211,283.

Indeed the quadric and quartic are a smooth complete
intersection: dependent gradients force all nonzero
coordinate squares equal, impossible since their sum is
zero and there are at most four. The intersection is
geometrically connected (e.g. from its complete-intersection
Koszul resolution and H^0(O)=the ground field), hence
geometrically integral by smoothness. Adjunction gives
canonical bundle O(2) and genus 9. The
[Hasse–Weil bound](https://www.aimsciences.org/article/doi/10.3934/amc.2018009)
gives at least p+1−18√p points. At most 32 lie on the
coordinate planes, by Bézout and smoothness; an integral
degree-8 curve cannot be contained in a coordinate plane
here (the quadric plane section has degree 2).
So p≥400 always has a full-support point. Exact enumeration
of sorted squared coordinates gives both lists below 400.

For m=p prime the odd sums have |a|,…,|d|≤2√p<p for p≥5,
so they are automatically units. They must also have
integer squared norm 4p. At each of the 725 primes
p≡2 mod 3 through 12000, enumerate the positive odd values
and join unordered square pairs of complementary sum.
For 686 primes there is **no** compatible blind integral
tuple. The first admissible blind tuple occurs at p=71,
with absolute values (1,3,7,15). Such a tuple is not a
construction of Williamson blocks and not a zero permanent.

## Explicit Turyn families, including large constructed orders

[Turyn's construction, with the block conditions recalled by
Barrera Acevedo et al.](https://researchmgt.monash.edu/ws/portalfiles/portal/257769490/257769080_oa.pdf#page=5),
gives symmetric circulant blocks for a prime power q≡1 mod 4,
with m=(q+1)/2, B differing from A only on the diagonal,
and D=C. Write a=x+1, b=x−1 after swapping A,B if needed,
and let c=d=y. Then x is even, y is odd, and x²+y²=q.
For q=3^(2s), the only possibilities are x=0 and |y|=3^s:
a sum of two squares divisible by 3 forces both terms
divisible by 3, and repeated division leaves a sum of
squares equal to 1.

When m=p^e, the squared sums reduce to (1,1,−1,−1) modulo p,
since q=2m−1. The four-row test gives 8, a nonzero residue.
The replay verifies the prime block lengths (3^16+1)/2,
(3^32+1)/2 and (3^64+1)/2 exactly, by trial division for
the first and Pocklington certificates for the next two,
giving orders 86,093,444, 3,706,040,377,703,684, and
6,867,367,640,585,024,969,315,698,178,564. No large matrix
expansion or valuation extrapolation is required.

There is a relation to the prior [nonsplit Paley II result](PALEY-II.md):
the two-packet conference form C₀=[[F,G],[G,−F]] has the
same Williamson form after doubling, exchanging the last
two block rows and negating the last three block rows.
Its four blocks are F+I,F−I,G,G. The present screen starts
instead from arbitrary Williamson blocks; the Turyn-type
row sum argument needs only the indicated block equalities.
It does not assume all such matrices are inequivalent to Paley.

```js
const mod=(x,p)=>(x%p+p)%p;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const perms=a=>a.length?a.flatMap((k,i)=>perms(a.filter((_,j)=>j!==i)).map(v=>[k,...v])):[[]];
const W=(a,b,c,d)=>[[a,b,c,d],[-b,a,-d,c],[-c,d,a,-b],[-d,-c,b,a]];
const formal=W(1,2,3,4), poly={};
for(const s of perms([0,1,2,3])){
  const e=[0,0,0,0];let sign=1;
  for(let i=0;i<4;i++){const z=formal[i][s[i]];e[Math.abs(z)-1]++;sign*=Math.sign(z);}
  poly[e]=(poly[e]??0)+sign;
}
for(const [str,z] of Object.entries(poly)){
  const e=str.split(",").map(Number);
  const want=e.includes(4)?1:e.filter(x=>x===2).length===2?-2:0;
  if(z!==want)throw Error("quartic");
}
const none=[], none4=[];
for(let p=5;p<400;p+=2)if(prime(p)){
  const s=[...new Set(Array.from({length:p},(_,x)=>x*x%p))].sort((a,b)=>a-b), sq=new Set(s);
  let any=false, full=false;
  for(let i=0;i<s.length;i++)for(let j=i;j<s.length;j++)for(let k=j;k<s.length;k++){
    const a=s[i],b=s[j],c=s[k],d=mod(-a-b-c,p);
    if(d<c||!sq.has(d)||!d||(a*a+b*b+c*c+d*d)%p)continue;
    any=true;if(a)full=true;
  }
  if(!any)none.push(p);if(!full)none4.push(p);
}
if(none.join()!=="5,11,23,29,47,53,83,149"||
  none4.join()!=="5,7,11,13,19,23,29,31,37,43,47,53,61,67,79,83,109,149,151,211,283")
  throw Error("local lists");
let good=0,bad=0,first;
for(let p=5;p<=12000;p+=6)if(prime(p)){
  const N=4*p,A=[];for(let a=1;a*a<=N;a+=2)A.push(a);
  const sums=new Map();
  for(const a of A)for(const b of A)if(b>=a&&a*a+b*b<=N){
    const s=a*a+b*b;if(!sums.has(s))sums.set(s,[]);sums.get(s).push([a,b]);
  }
  let hit;
  for(const [s,l] of sums)if(s<=2*p)for(const [a,b] of l)
    for(const [c,d] of (sums.get(N-s)??[]))if(b<=c&&(a**4+b**4+c**4+d**4)%p===0)hit=[a,b,c,d];
  if(hit){bad++;first??=[p,hit];}else good++;
}
if(good!==686||bad!==39||first[0]!==71)throw Error("integral list");
const f=[2,4,16,32,64].map(e=>(3n**BigInt(e)+1n)/2n);
const pow=(a,e,n)=>{let r=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)r=r*a%n;return r;};
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
if(!f.slice(0,3).every(p=>prime(Number(p))))throw Error("trial prime");
for(let i=3;i<f.length;i++){
  const p=f[i],factors=[41n,f[i-1]],F=factors[0]*factors[1];
  if((p-1n)%F||F*F<=p||pow(2n,p-1n,p)!==1n||
    factors.some(l=>gcd(pow(2n,(p-1n)/l,p)-1n,p)!==1n))throw Error("Pocklington");
}
const sequences=[[1,1,-1,-1,1],[-1,1,-1,-1,1],[1,-1,-1,-1,-1],[1,-1,-1,-1,-1]];
for(let d=0;d<5;d++){
  const C=sequences.reduce((s,x)=>s+x.reduce((t,y,i)=>t+y*x[(i+d)%5],0),0);
  if(C!==20*(d===0))throw Error("m=5 control");
}
console.log({none,none4,good,bad,first,largeOrders:f.slice(2).map(p=>String(4n*p))});
```
