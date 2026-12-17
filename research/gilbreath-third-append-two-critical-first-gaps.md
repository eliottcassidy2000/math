# Third-step Gilbreath failures require one of the two largest first gaps

**Result.** Under the same reported finite inputs as the [four-terminal-gate result](https://github.com/eliottcassidy2000/math/blob/36d54bac7207acd402b978589a15e30a9a68c5a6/research/gilbreath-third-append-last-four-gates-and-prime-witness.md), starting at an actual prime in the range from 1,742,539 to the Sponaugle endpoint, a three-append failure can only begin with one of the two highest half-gaps in the old band. The terminal bits decide exactly which of these two can fail on a later append.

Let a be the old length-L driver edge, S=sum a and U=S+1 its ceiling. Let m be the last nonzero index. Define “dangerous x” to mean that for this first half-gap x there are positive second and third gaps within their successive ceilings such that the third leading value fails. Then
```
x=S    is dangerous iff an adjacent 11 starts at m−3, m−2 or m−1.
x=S+1  is dangerous iff the last driver is 1 or the final three drivers are 110.
```
Every 1<=x<=S−1 permits every second and every third positive gap up to their respective ceilings. This is a finite all-choice statement, not a proof of indefinite renewal.

## The height barrier forces all-plus transport

The argument applies to any old positive-band edge with two-step renewal, with drivers binary from D>=1, with sum T of the suffix starting at D larger than the maximum old height H, with m>=D+3, and with every possible third-failure gate before D already ruled out. The published numerical inputs verify these premises in the stated prime range: D=1199 and H<=738; the permanent 3,902 late odd drivers guarantee T>H and m>=D+3, and rule out all earlier gates even in an edge after two hypothetical appends.

Write b for the first new edge and c for the second new edge, as in the [second-neighbor inequality](https://github.com/eliottcassidy2000/math/blob/36d54bac7207acd402b978589a15e30a9a68c5a6/research/gilbreath-third-append-last-four-gates-and-prime-witness.md#second-neighbor-inequality). Put S_i=sum_(j>=i) a_j. At any late gate i<=L−2 able to open a positive hole, equality in that inequality gives
```
a_i=a_(i+1)=1,   b_i=b_(i+2)+2,
c_(i+2)+c_(i+3)=b_(i+2),   c_j=0 for j>=i+4.
```
In particular b_i>=2. If i<=L−4, write u=a_(i+2), v=a_(i+3). The zero c-tail implies b_(i+4)=0 and hence b_(i+3)=v=c_(i+3). With t=b_(i+2) this gives t>=v and |t−u|=v. For binary u,v these imply t=u+v, so b_i=S_i. If i=L−3, the same computation uses b_L in place of v and gives b_i=S_i+b_L. If i=L−2, the identity b_i=2+b_L gives the same formula. At i=L−1 a failure requires b_(L−1)=2, a_(L−1)=1, and b_L=1; again b_i=S_i+1.

In all cases b_i>=S_i and b_i>=2. Once a carry falls into {0,1} along the old binary suffix, it cannot leave. To reach b_i>=2 it therefore takes only the positive subtraction branches from D to i. This gives b_D>=S_i+sum_(D<=j<i)a_j=T>H. Likewise a carry <=H can never escape [0,H] under any old driver. Thus all steps before D also subtract, forcing x=b_i+sum_(j<i)a_j. This proves x=S or S+1, with x=S+1 possible only at one of the three final old gate positions.

## Exact terminal tests

For x=S, b_L=0. The terminal gate L−1 cannot fail, and the previous adjacent-11 construction gives exactly the stated condition, including the near-terminal cases with zero padding.

For x=S+1, we have b_L=1. If the final old bit is 1, prescribe the second new edge's terminal three values (3,1,0) by all-positive inversion up to i=L−1. This opens a positive hole as before. If the final bit is 0, i=L−2 and L−1 are excluded, and i=L−3 requires an old final 110. Conversely, for 110 the first new edge has terminal four entries (3,2,1,1). By all-positive inversion up to i=L−3, set c_i=5 to give terminal (5,2,0,1,0). The second gap is within its ceiling: at that gate 5 is already the sum of its first two remaining b drivers. Since c_i exceeds all later c values by 2, the positive third gap obtained by summing preceding c drivers yields leading 3, and is within its ceiling.

On the actual primes in the reported range, the first half-gap is at most 738, far below S, so it cannot choose either bad boundary value. The theorem gives more, since the entire interval [1,S−1] is allowed regardless of primality. The calculation also explains why the [earliest prime-only obstruction](https://github.com/eliottcassidy2000/math/blob/36d54bac7207acd402b978589a15e30a9a68c5a6/research/gilbreath-third-append-last-four-gates-and-prime-witness.md#earliest-all-prime-three-append-obstruction-by-ending-prime) starts at x=S=4. Its endpoints are not consecutive.

## Exhaustive small check

The following audit uses D=1, all binary suffixes up to eight entries, and initial height up to four. It discards edges failing any premise, including the early-gate premise. Of 1,105 eligible edges, both boundary inputs are dangerous on 639, S alone on 165, S+1 alone on 189, and neither on 112.

```js
function check(){
 let cases=0,pairs=0,lo=0,hi=0,both=0,neither=0,skipEarly=0;
 function f(a,x){const b=[x];for(const z of a){x=Math.abs(x-z);b.push(x);}return b;}
 function cap(a){return 1+a.reduce((s,t)=>s+t,0);}
 function gates(a){let U=1,g=[];for(let i=a.length-1;i>=0;i--){if(a[i]>U+(i===0))g.push(i);U+=a[i];}return g;}
 for(let L=5;L<=9;L++)for(let a0=1;a0<=4;a0++)for(let mask=0;mask<2**(L-1);mask++){
  const a=[a0,...Array.from({length:L-1},(_,j)=>(mask>>j)&1)],m=a.findLastIndex(Boolean),S=cap(a)-1;
  if(S-a0<=a0||m<4||gates(a).length)continue;
  let found=new Set();let okay=true;
  for(let x=1;x<=S+1;x++){
   const b=f(a,x);if(gates(b).length){okay=false;break;}
   for(let y=1;y<=cap(b);y++){const c=f(b,y),g=gates(c);pairs++;if(g.includes(0)){okay=false;break;}if(g.length)found.add(x);}
   if(!okay)break;
  }
  if(!okay){skipEarly++;continue;}
  const lower=[m-3,m-2,m-1].some(i=>a[i]&&a[i+1]);
  const upper=a[L-1]===1||(a[L-3]===1&&a[L-2]===1&&a[L-1]===0);
  const expect=[...(lower?[S]:[]),...(upper?[S+1]:[])];
  if(JSON.stringify([...found])!==JSON.stringify(expect))throw Error(JSON.stringify({a,expect,found:[...found]}));
  cases++;if(lower&&upper)both++;else if(lower)lo++;else if(upper)hi++;else neither++;
 }
 return {cases,pairs,lo,hi,both,neither,skipEarly};
}
const r=check();
if(JSON.stringify(r)!==JSON.stringify({cases:1105,pairs:139120,lo:165,hi:189,both:639,neither:112,skipEarly:98}))
  throw Error(JSON.stringify(r));
console.log(r);
```
