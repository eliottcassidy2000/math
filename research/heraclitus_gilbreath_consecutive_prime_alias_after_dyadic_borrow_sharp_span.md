# A sharp 74-unit consecutive-prime alias after the dyadic borrow bit

Work with interior windows of six consecutive odd primes. The five inputs are **half-gaps**. Depth zero means the first input, and depth four is the apex. This is not the Gilbreath wall anchored at prime 2. The question is whether the named second-bit borrow read, which really does distinguish 1 from 3, can turn into a test for height exactly 1 once a wheel and stronger integer marks are supplied.

## Sharp actual-prime pair
Match the first odd address at depth four, the exact first and last half-gaps, exact total span, each input modulo 4, and every comparison sign in the absolute-difference cone (with ties separate). Then the entire cone agrees modulo 4 by signed propagation; in particular the named second-bit borrow read agrees, with identical endpoint calibration. The smallest span for a pair whose apices are 1 and another height is **74**, and its pair of half-gap words is unique with labels 1 versus not 1:

| first prime | next five primes | half-gap word | left edge from depth 0 |
|---:|---|---|---|
| 9,382,199 | 9,382,207; 9,382,223; 9,382,259; 9,382,271; 9,382,273 | (4,8,18,6,1) | (4,4,6,4,1) |
| 7,340,159 | 7,340,167; 7,340,183; 7,340,227; 7,340,231; 7,340,233 | (4,8,22,2,1) | (4,4,10,4,9) |

The earliest mismatch, at depth two, disappears at depth three, although the depth-four first odd heights are different. The first primes even agree modulo 17#: their difference is 2,042,040 = 4 × 17#. For optimality, first odd at depth four means the first four half-gaps are even and the last odd, by induction using the left-edge Pascal transform over F2, whose coefficient on the newest input is 1. Starts 3 and 5 begin with half-gap 1 and cannot qualify. For starts above 5 it is necessary that the six offsets omit a class at 3 and 5, and no prime >6 is an extra constraint. Enumerate positive half-gap compositions of odd total 9 through 37 by those parities; retain admissible ones of apex 1 modulo 4 and key them by the first and last entries, coordinatewise residues and full comparison signs, with total held fixed. The executable finite certificate below finds exactly the displayed cross-class pair and independently proves the two starts are consecutive via trial division of every site in the interval.

There is a sharp point about earlier information: no distinct pair with the specified exact endpoints, span and signs can match the full exact prefix of left heights through depth two. On a sign chart, the unrolled left value at depth k is a linear form in the first k+1 entries in which the last entry has coefficient ±1 when preceding comparisons are strict. Here the two endpoint and span marks already force the same tape if the early left height at depth 2 agrees, including at ties: a tied gate fixes the moving parent exactly or ties both evaluations. More directly, a known first half-gap and exact first height plus its comparison sign gives the second input. The first parent at depth two is now known; its output and comparison sign give the other parent, whose sign gives the third input. The span then gives the fourth. The displayed actual pair matches the maximum full prefix, through depth one.

## Why the matching chart forces 1 versus at least 9

This is a structural restriction, not an accident of the search. If two tapes have the same complete comparison chart, the apex difference is the same linear form on their input differences, with integer coefficients c_i and c_i congruent to binom(d,i) mod 2. Indeed each gate is a fixed signed difference; at a tie one may select either sign since the difference vanishes on both tapes. Thus on dyadic depth d, equal endpoints and mod-Q input equality already force the apices to agree mod 2Q, even without equal span. With Q=4, height 5 is impossible under these stronger marks, unlike when only the odd boundary directions are kept. For the 74-span pair we attain 1 and the first possible rival 9.

More generally, for depth d≥3 with exact endpoints **and equal span**, a universal extra factor of two for all fixed comparison charts occurs precisely when d is a power of two or one less than a power of two. The allowed input differences are Q multiples of interior integer vectors of sum zero. The factor occurs exactly when the parities of all interior c_i are identical. Lucas shows they are all even for powers of two and all odd for Mersenne depths. Otherwise a nonzero proper submask of d and a missing low bit give opposite interior parities. On the all-positive comparison chart, realized for example by x_i=C 2^i with C large compared with Q, move Q between those two interior sites and the apex changes by an odd multiple of Q without changing signs. For dyadic depths d≥4 the extra factor cannot be uniformly improved to four: in this chart select i=1 and d/2, whose signed coefficients have 2-adic valuations at least 2 and exactly 1, respectively. At Mersenne depth use a pair of symmetric interior indices with opposite signed coefficients, both odd. These classification sharpness examples are positive integer tapes, not necessarily prime windows.

## Any fixed dyadic input precision
Let m = 2^j for even j≥2, and take the two inputs
```
A = (4, m+4, 2m+10, m+2, 1)
B = (4, m+4, 3m+10,    2, 1).
```
The same cone comparison signs hold strictly for both. The depth-two rows are (6,2,7) and (m+6,m+2,3m+7), and the depth-three rows are (4,5) and (4,2m+5). The first odd left height is at depth four: 1 and 2m+1. All input residues agree mod m; the apices agree even mod 2m. Total span is 8m+42. The common sign array allows genuine normalized values, not only a parity-board lift.

Divide the union of the two prime-offset templates by 2. It is
```
{0, 4, m+8, 3m+18, 4m+18, 4m+20, 4m+21}.
```
Only 3,5,7 need checking for the union (mod 2 use the actual even offsets). Since m≡1 mod 3 the union uses two classes; since m≡1 or 4 mod 5 it uses four; since m≡1,2,4 mod 7 it uses five or six. Thus every finite wheel permits a common start residue for the two templates. If desired, on each template separately use fresh odd primes larger than the whole span, one per skipped even offset, to force all skipped odd sites composite without interfering with its marks; CRT preserves the common starting phase on the original wheel. Those extra guards necessarily differ between the alternatives. This is an exact admissible family, **not** a claim of actual primes for every j, nor that complete named guard reports are identical. The actual j=2 pair above suffices to rule out a universal local height-1 test from the specified reads.

This extends [the consecutive 1/3 borrow-check witness](https://github.com/eliottcassidy2000/math/blob/ee7346efeed5213b3f9265648778ef4322234a19/research/gilbreath-dyadic-height-one-bit-prime-wheel-alias.md): that pair is separated by the borrow bit; this pair passes it, even with the full comparison chart. The [prime-valued 1/5 orientation alias at the anchored wall](https://github.com/eliottcassidy2000/math/blob/f0ec233fd4cae93db0a96fcd96e4d6955a688466/research/gilbreath-dyadic-left-wall-orientation-bit-and-minimal-prime-valued-alias.md) skips primes; the present witnesses do not, but they are interior half-gap cones. Neither result settles the required height bound on the globally anchored wall.

## Exact executable replay

```js
function read(a){
 let t=a.slice(), signs=[], left=[a[0]], offsets=[0];
 for(const x of a)offsets.push(offsets.at(-1)+2*x);
 while(t.length>1){let z=t.slice(1).map((x,i)=>x-t[i]);signs.push(z.map(Math.sign).join(','));t=z.map(Math.abs);left.push(t[0]);}
 return {h:t[0],signs:signs.join(';'),left,offsets};
}
function good(o){return [2,3,5,7].every(p=>new Set(o.map(x=>x%p)).size<p);}
function prime(n){if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;}
const A=[4,8,18,6,1],B=[4,8,22,2,1],hits=[];
for(let n=9;n<=37;n+=2){
 const banks=new Map();
 for(let a=2;a<=n-7;a+=2)for(let b=2;b<=n-a-5;b+=2)
 for(let c=2;c<=n-a-b-3;c+=2)for(let d=2;d<=n-a-b-c-1;d+=2){
  const g=[a,b,c,d,n-a-b-c-d], r=read(g);
  if(!good(r.offsets)||r.h%4!==1)continue;
  const key=JSON.stringify([g[0],g[4],g.map(x=>x%4),r.signs]);
  const v=banks.get(key)||[[],[]];v[+(r.h!==1)].push(g);banks.set(key,v);
 }
 for(const [u,v] of banks.values())for(const x of u)for(const y of v)hits.push([n,x,y]);
}
if(JSON.stringify(hits)!==JSON.stringify([[37,A,B]]))throw Error('minimum');
for(const [start,a,h] of [[9382199,A,1],[7340159,B,9]]){
 const r=read(a), actual=[];
 for(let i=0;i<=74;i++)if(prime(start+i))actual.push(i);
 if(String(r.offsets)!==String(actual)||r.h!==h)throw Error('prime window');
}
for(let j=2;j<=24;j+=2){
 const m=2**j,a=[4,m+4,2*m+10,m+2,1],b=[4,m+4,3*m+10,2,1];
 const x=read(a),y=read(b);
 if(!good(x.offsets.concat(y.offsets))||x.h!==1||y.h!==2*m+1||
    x.signs!==y.signs||x.left.slice(0,4).some(h=>h%2)||y.left.slice(0,4).some(h=>h%2)||
    a.some((h,i)=>(h-b[i])%m))throw Error('family');
}
console.log('sharp span 74, unique paired words, both prime replays, 12 dyadic lifts');
```
