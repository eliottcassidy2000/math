# Exact retirement of a prime-gap prefix is a binary flank clock

The proposed exterior 3t>i in the [opposite-staircase experiment](https://github.com/eliottcassidy2000/math/commit/5a134146f325553c2c150c6b02e45236ee1e2a34) is equivalent to retirement of every first-N prefix by time ceil(N/4). That equivalence also follows from the [interleaved boundary theorem](https://github.com/eliottcassidy2000/math/blob/966b7bcbced0d18d07113475fffad4b49e6f9f6b/research/gilbreath-opposite-staircase-boundary-complete.md). Here is a sharper update for retirement itself.

Let R(n) be the first binary row of a prefix with n entries. Count the empty row at depth n as binary if needed. The rightmost old cell at depth t<n is B_t. Append u and let W_t be the new rightmost cell. Then W_0=u and W_(t+1)=|W_t−B_t|. Put d=R(n).

**Exact update.** No earlier depth can retire the enlarged prefix, since it contains the old nonbinary row. If W_d≤1, the enlarged prefix retires at d. Otherwise W_d=h≥2, and its retirement is **the cut just after the (h−1)-st one on the old right flank starting at depth d**. If there are too few ones before the end, retirement occurs only at the empty row of depth n+1. Indeed all old B_t for t≥d are 0 or 1 and the only new cell at each depth is the moving rightmost cell. As long as it is tall, a zero leaves it unchanged and a one subtracts one; after it reaches 1 it stays binary. This is a literal first-passage test, not an independence assumption.

**All attainable next retirement times when u is unrestricted.** They are d, every t+1 with d≤t<n and B_t=1, and n+1. There are no others. All are realizable: for any desired W_d=h choose u=h+sum_(t<d) B_t, the positive branch of the [curried composition](https://github.com/eliottcassidy2000/math/commit/da28981f4c4b700a9f012e730c503d81290066eb). Thus a flank zero rules out the corresponding change of retirement for *every* possible appended value. With an actual prime gap u must instead lie in its arithmetic feasible set; the same inverse formula gives the exact permitted bands.

## Numerical control, not a prime proof

On the first 8,192 half-gaps starting at 3, the bound R(N)≤ceil(N/4) is tight only at N=3,4 and 29 through 36. The largest one-append increases through that experiment are successively:
```
N      old R    new R
3        0        1
29       4        8
899     26       34
2809    38       47
```
The last checked prefix retires at 64. The record jump is nine, so a bound on the one-append change of one alone could not prove the stronger staircase. Conversely, the staircase bound for every prefix is equivalent just to the prefixes of length divisible by four: each shorter prefix is contained in the next length-4k prefix and has the same proposed depth ceiling. On a finite tape the last partial block can be checked separately.

The integer geometry is a pair of aligned edge histories; the clock along their overlap is the actual binary flank, not a nominal length, exactly as a Collatz stopping-time argument must retain the actual itinerary. This is a comparison of structures, not a Collatz conjugacy or a uniform bound on prime-gap retirement.

## Independent streaming replay

```js
const P=[];
for(let p=3;P.length<8193;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
const B=new Uint16Array(P.length), ties=[], records=[];
let d=0,best=0;
for(let n=0;n+1<P.length;n++){
 let h=(P[n+1]-P[n])/2,e=n+1;
 for(let t=0;t<=n;t++){
   const sibling=B[t];
   B[t]=h;
   if(e===n+1&&t>=d&&h<=1)e=t;
   h=Math.abs(h-sibling);
 }
 if(e===Math.ceil((n+1)/4))ties.push(n+1);
 if(e-d>best){best=e-d;records.push([n+1,d,e]);}
 d=e;
}
if(d!==64||ties.join()!=="3,4,29,30,31,32,33,34,35,36"
 ||best!==9||records.map(r=>r.join()).join(";")!=="3,0,1;29,4,8;899,26,34;2809,38,47")
 throw Error(JSON.stringify({d,ties,best,records}));
```