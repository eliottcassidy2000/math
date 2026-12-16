# A fixed six-flip generator for every consecutive-gap cubic Smith defect

At centers 0,D,2D+1, write the first-jet columns as E(x)=(1,x,binom(x,2)), with their entries in grades 1,2,3. The first slab also has a fixed quota-preserving signed switch with jet (a,b,c). The first component a is irrelevant to integer generation because E(0) is present. For every D≥1, the augmented lattice has index one **if and only if**
    (b,c) is one of (0,1), (0,−1), (−2,1), (2,−1).

In particular, the fixed switch
    add {3,6,10}; drop {2,8,9}
has jet (0,−2,1). Six is the minimum number of distinct flips for a fixed universal switch in the first slab at nonnegative offsets, and span 8 is sharp at that cost. This complements the [two adjacent-swap bank](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/research/gilbreath-cubic-consecutive-gaps-two-fixed-adjacent-swaps.md), which reserves fewer sites but needs two abstract directions, and the [eight-flip D-dependent generator](https://github.com/eliottcassidy2000/math/blob/08451b3b896b2643dbd314cd86162c73554cad95/research/gilbreath-consecutive-gap-smith-physical-eight-flip-generator.md), which has different marked jet and separate slab-local neutrality.

## Exact classification

Eliminate grade one using E(0). The rank-two matrix has columns (D,binom(D,2)), (2D+1,binom(2D+1,2)), (b,c). Its first minor is D(D+1)(2D+1)/2. At an odd prime p dividing that minor, the three cases D=0,−1,−1/2 mod p are disjoint and force, respectively, c,c+b,4c+3b to be units to get full rank. Each branch is attainable at every odd p. At p=2 the determinant is even exactly for D=0 or 3 mod 4, and those branches force c and c+b respectively to be odd. Therefore c and c+b have to be signed units ±1, and for each of those four choices 4c+3b=c+3(c+b) is ±2 or ±4, as needed. This gives both directions at every prime.

## Sharp physical support

Negate the switch if necessary so that c=1 and b is 0 or −2. For at most four flips, the nonnegative positions can be paired coordinatewise if their signs alternate or are separated; such a comparison gives b,c with the same weak sign. If b=0 in such a comparison, the only equal pair of distinct positions in the second binomial coordinate is {0,1}, which also agrees at grade three. So only a crossing comparison remains. In the orientation where the extremes are added, write the four positions as x<y<z<w. Then b=B_R−B_L, where B_R=Σ_(z≤t<w)t and B_L=Σ_(x≤t<y)t; the third-moment difference is given by the same sums with binom(t,2). If b=0, the increasing ratio (t−1)/2 gives c≥B_R≥2. If b=−2, the same ratio bounds the difference below by
    ((z−y+1) B_R−2(y−2))/2 ≥ B_R−(y−2) ≥ 3.
In the opposite sign orientation, b=0 or −2 requires the extreme-minus-middle b to be nonnegative, so its c is strictly positive and the oriented c is negative. Therefore four slots cannot work. The displayed six-site switch has b=−2 and c=1. A complete span≤8 replay follows: for each relative mask, solve the shift exactly from the first or second nonzero coordinate (as a polynomial in the shift).

```js
const bin=(n,k)=>k===1?n:k===2?n*(n-1)/2:n*(n-1)*(n-2)/6;
const got=[];
for(let s=5;s<=8;s++)for(let word=0;word<3**(s+1);word++){
 let q=word,A=[],B=[];
 for(let i=0;i<=s;i++){const d=q%3;q=(q-d)/3;if(d===1)A.push(i);if(d===2)B.push(i)}
 if(A.length!==3||B.length!==3||![...A,...B].includes(0)||![...A,...B].includes(s))continue;
 const [a,b,c]=[1,2,3].map(k=>A.reduce((v,x)=>v+bin(x,k),0)-B.reduce((v,x)=>v+bin(x,k),0));
 for(const v of [0,-2]){
  const t=a?(v-b)/a:b!==v?-1:b?(1-c)/b:c===1?0:-1;
  if(Number.isInteger(t)&&t>=0&&b+t*a===v&&c+t*b+t*(t-1)/2*a===1)
    got.push([s,A.map(x=>x+t),B.map(x=>x+t)]);
 }
}
if(JSON.stringify(got)!=="[[8,[3,6,10],[2,8,9]]]")throw Error(JSON.stringify(got));
```

## Odd dilations preserve the same defect direction

Dilate the six addresses by any positive odd f and shift them by (1−f)/2. All new addresses remain nonnegative. Because grade one is zero, grade two scales to −2f² and grade three before the shift is 2f²−f³. After the shift it becomes f². The resulting vector is exactly f² times the same universal generator, not just a congruent direction at some selected spacings. This is an odd-radix scaling rule (e.g. f=3^j). Formal index one still permits large coefficients and does not promise physical signs for the switch.
