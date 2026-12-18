# One base-four Prouhet switch survives the full six-chunk histogram profile

Take all 576 six-chunk words with the [fixed 32-histogram cap-42 profile](https://github.com/eliottcassidy2000/math/blob/b1874f75f2f459c6e23a481f475b0fdfa5c12b49/research/riemann-gilbreath-six-chunk-full-profile-prime-veto.md). Keep the full two-chunk suffix and the exact colored positional moments (each digit color read separately) at **every** one of the sixteen marked shifts.

There is exactly **one** surviving unordered pair after the base-four moments through degree two: **33296754107** and **33319978427**. In base four the six changed positions, counting from zero on the right, exchange a 2 with a 0 as follows:
```
{6,10,11}  ↔  {7,8,12}.
```
Both triples have sum 27 and sum of squares 257. The signed generating polynomial for membership in digit 2, first word minus second, is
```
z^6(1−z−z²+z⁴+z⁵−z⁶) = z^6(1−z)(1−z²)(1−z³).
```
The coincident middle subset sum in the three factors cancels, giving a six-site switch rather than the eight marked sites in the standard degree-two Thue–Morse block.

Both words end in the same low two chunks (value 1467). Since 1467+294<4096, every shift stays entirely in those chunks. Thus both the base-four and base-eight *histograms* continue to match on every shifted word, and so do the base-four positional moments through degree two. The degree-three base-four moments differ. Neither word passes the original prime wheel {3,5,7,13}. Consequently the answer depends on the register: there is a genuine base-four switch before the wheel, but **there is no such degree-two switch among the 62 wheel survivors**. If the marks include base-eight colored first moments (or base-64 chunk-colored first moments), no pair survives even before the wheel.

| Register in addition to the original profile | Full-profile equivalent pairs | Wheel-survivor equivalent pairs |
|---|---:|---:|
| Base-four colored moments through degree 1 | 113 | 3 |
| Base-four colored moments through degree 2 | 1 | 0 |
| Base-four colored moments through degree 3 | 0 | 0 |
| Base-eight colored moments through degree 1 | 0 | 0 |
| Base-64 colored moments through degree 1 | 0 | 0 |

## Exact replay

Start with the source replay, add a list `complete=[]` next to `eligible`, and append `complete.push(n)` immediately after `total++`. Then append:

```js
function signature(n,b,d){
 const S=Array(b*d).fill(0);
 for(let i=0;n;i++,n=Math.floor(n/b))for(let j=1;j<=d;j++)S[(j-1)*b+n%b]+=i**j;
 return S.join(',');
}
function tally(N,b,d){
 const groups=new Map();
 for(const n of N){
  const key=[n%4096,...H.map(h=>signature(n+h,b,d))].join('|');
  (groups.get(key)??groups.set(key,[]).get(key)).push(n);
 }
 const collisions=[...groups.values()].filter(x=>x.length>1);
 return [groups.size,collisions.reduce((s,v)=>s+v.length*(v.length-1)/2,0),collisions];
}
if(complete.some(n=>n%4096!==1467))throw Error('suffix');
const rows=[tally(complete,4,1),tally(complete,4,2),tally(complete,4,3),
            tally(complete,8,1),tally(complete,64,1),tally(eligible,4,1),tally(eligible,4,2)];
if(JSON.stringify(rows.map(x=>x.slice(0,2)))!=='[[471,113],[575,1],[576,0],[576,0],[576,0],[59,3],[62,0]]')throw Error('census');
if(rows[1][2].sort().join()!=='33296754107,33319978427')throw Error('pair');
```

This exhausts the fixed profile, not every possible cap-42 digit profile. The switch is an integer-word identity, not a pair of actual consecutive-prime windows.
