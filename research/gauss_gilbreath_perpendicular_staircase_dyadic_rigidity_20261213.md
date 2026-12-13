# When can a Gilbreath defect touch the outer staircase?

**Exact saturation theorem for a marked strip.** On columns 0,...,d let x_d(t)=1 and x_i(t+1)=|x_i(t)-x_(i+1)(t)| for i<d, with initial values in [0,M] integers and M>=2. The known upper settling time for column 0 is T=d(M-1). A nonbinary value at T-1 is possible at every d for M=2 or 3. For **every M>=4 it is possible exactly when d is a power of two**. The cap-three extremizer is unique at every width. For odd M>=5 the extremizer at a dyadic width is uniquely (M,0,...,0,1). These are statements about a certified unit wall, not about the unmarked prime array.

Start with the [original strip bound](https://github.com/eliottcassidy2000/math/commit/ad81ccdbc18760b2457c62b94c79399d94325ac2), the [parity-toll staircase](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125), and the [cap-three odd strands](https://github.com/eliottcassidy2000/math/commit/42bc26d62b1508e5b90c7a9a1b6106b70c8849bf). Our additional constraint is a shared parity tape between nested maximal triangles; separate route relaxations need not respect it.

## The two slopes meet at the tier corners

Extend the strip by zero columns to the right of d. This realizes the unit wall without an external update. The maximum cap lemma says a height h apex from a row capped by h has every top cell in {0,h}. For completeness, its parents are {0,h}; when an entire child row segment is in {0,h} with an h, the h exposes its parents and neighboring zero edges enforce equality, so the alphabet extends across the whole parent interval. Iterate.

It follows that column i<d is at most max(1,M-floor(t/(d-i))) at time t: on an interval of d-i time steps, the largest height cannot persist if the top interval contains the wall. More explicitly, prove the bound simultaneously by induction on the number k of completed strips of width d-i. At time (k-1)(d-i), all columns i,...,d-1 are at most M-k+1 by the previous bound (their widths are smaller); then the wall prevents this maximum in column i after d-i steps. The bound persists by the simultaneous induction with arbitrary t>=k(d-i).

If x_0(T-1)>=2, then for every k=0,...,M-2,
```
x_0((k+1)d-1) = M-k
x_i(kd) belongs to {0,M-k} for every i<d.
```
To see the first assertion backwards, let k>=1 and h=M-k. At time kd-1 all columns i>=1 (including the wall) have height <=h, since k(d-i)<=kd-1. At time (k+1)d-1 the apex h cannot have an entirely h-capped top row at time kd-1: that top interval includes the wall 1. Hence the sole possible higher ancestor is column 0, bounded by h+1. This forces equality there. The second assertion uses the max lemma from kd to (k+1)d-1, whose top interval is exactly the interior.

Write b(t) for the strip's parity vector including the wall and S for the nilpotent shift (Sb)_i=b_(i+1), with (Sb)_d=0. Then b(t)=(1+S)^t b(0) over F2. If M-k is even at a saturated corner, b(kd)=e_d, the impulse supported on the wall.

- For even M>=4 the even corners k=0 and k=2 occur. For odd M>=5 the even corners k=1 and k=3 occur. Either pair forces (1+S)^(2d)e_d=e_d.
- The least nonconstant power of S occurring in (1+S)^(2d) is 2^v2(2d), by binary factorization. It survives on e_d exactly when its exponent is <=d. Thus the corner requirement is 2^v2(2d)>d, equivalent to d being a power of two.
- For dyadic d, the explicit impulse (M,0,...,0,1) works. Its binary suffix sends a 1 to column 0 exactly on updates t≡d-1 mod d (the coefficient binom(t,d-1) mod 2). Each such update subtracts one until the height reaches 1. If M is odd, the first even corner forces b(0)=(1+S)^(-d)e_d. At dyadic d this is e_0+e_d; the initial top alphabet then gives uniqueness.

## Cap two and the unique cap-three address

At M=2 the last possible apex (time d-1) sees no wall. Exactly half the words on {0,2} give a height-2 apex: the nonzero Pascal row is one linear test. Hence exactly 2^(d-1) extremizers.

At M=3 saturation forces b(d)=e_d and initial interior alphabet {0,3}; therefore it determines the entire initial row: multiply the interior bits of (1+S)^(-d)e_d by 3 and leave the wall at 1. Conversely this seed has b(d-1)=(1+S)^(-1)e_d, all ones. The cone for column 0 at t=d-1 excludes the wall and has alphabet {0,3}, giving height 3. Every other column has cap 2 there, hence value 1 by parity. At t=d the result is the single height-2 impulse at 0, and the wall 1. That impulse survives a further d-1 steps, because its cone has not seen the wall and its leftmost coefficient is 1. For d=3 the unique seed is (0,0,3,1); for d=5 it is (0,0,3,3,3,1). The inverse Newton coefficients are the exact instruction tape, not just a count of possible routes.

## First arithmetic transport

Use normalized raw gaps raw/2-1 on the top interior of a marked strip. If M=0 mod 3, both extreme raw gaps 2 and 2(M+1) have the same nonzero residue mod 3, so they cannot occur consecutively between primes all above 3. The maximum then drops by time 1. If M=1 mod 3, those residues are opposite: three extreme gaps must alternate, so their second difference is zero. The maximum drops by time 2. For cones reaching the artificial wall, the same cap lemma already excludes the maximum (the top includes 1). Consequently these conservative bounds restart the geometric settling budget at 1+d(M-2) and 2+d(M-2), respectively, if the strip actually has the marked unit wall. At M=2 mod 3 one extreme step is zero mod 3, so this particular arithmetic cut gives no bound. The open transport is a supply of genuine prime-gap corridors long enough to present a certified wall. Neither this local transport nor any numeric comparison proves the global staircase confinement or Gilbreath.

## Exact replay (Node)

```js
function assert(ok,msg){if(!ok)throw Error(msg)}
const pow2=d=>(d&(d-1))===0;
function step(a){for(let i=0;i+1<a.length;i++)a[i]=Math.abs(a[i]-a[i+1])}
function hits(a,T){a=a.slice();for(let t=0;t<T;t++)step(a);return a[0]>1}
function oddSeed(d){const a=Array(d).fill(0).concat(1);for(let t=0;t<d;t++)for(let i=d-1;i>=0;i--)a[i]^=a[i+1];return a.map((v,i)=>i===d?1:3*v)}
let checked=0,witnesses=0;
for(let d=1;d<=7;d++)for(let M=2;M<=5;M++){
 let n=0;for(let c=0;c<(M+1)**d;c++){
   const a=Array(d+1).fill(1);let k=c;
   for(let i=0;i<d;i++){a[i]=k%(M+1);k=Math.floor(k/(M+1))}
   const T=d*(M-1);
   assert(!hits(a,T),JSON.stringify({d,M,a,T}));
   if(hits(a,T-1)){
      n++;
      if(M===3)assert(a.join()==oddSeed(d).join(),"unique cap 3");
      if(M>=4&&(M&1))assert(a[0]===M&&a.slice(1,d).every(x=>x===0),"odd cap exact witness");
   }
   checked++;
 }
 assert((n>0)===(M<=3||pow2(d)),"sharpness");
 if(M===2)assert(n===2**(d-1),"cap two count");
 if(M===3)assert(n===1,"cap three count");
}
for(let d=1;d<=256;d++){assert(hits(oddSeed(d),2*d-1),"arbitrary width");witnesses++}
console.log({checked,witnesses});
```
