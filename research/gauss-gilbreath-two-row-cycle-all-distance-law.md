# Two rows only: exact Gilbreath phase banks at every distance ≥4

Let the phase period h be a power of two, and suppose the h base phase bits have known total parity. In relative depths 0 and 1, a physical report is a singleton or the XOR of a cyclically adjacent phase pair. For every target distance d with 4≤d≤h, the exact number of fixed reports using **only these two rows** is
```
dh/2
```
provided the physical lane is long enough for the copies below. No physical cell is reread. For two wrong reports, d=5, lane length 2h−1 suffices, and the budget is exactly **5h/2**. On the [128 actual depth-25 prime lanes](https://github.com/eliottcassidy2000/math/blob/cb39126dba1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), use eight base reads and twelve next-row reads, stopping at depth 26 with exactly 20 fixed queries. In contrast the unrestricted-depth optimal fixed budget is [15 nonsystematic or 16 systematic](https://github.com/eliottcassidy2000/math/blob/67a8ec4bc6f6df8a016c30c63bc8f67a28e1a413/research/gilbreath-two-lie-optimal-fifteen-read-physical-bank.md).

## Why the two-row budget is exact

The h legal difference words consisting of a cyclically adjacent pair of flips each need distance d. Every allowed report distinguishes exactly two of those h differences, since its support has two cyclic boundary transitions. Sum the h requirements: any fixed bank in these rows, systematic or not, must have at least dh/2 reports.

Write d=2a+2 in the even case. Take the h systematic reads and a full copies of the cycle of h adjacent checks. Use next-row positions kh+i for 0≤k<a and 0≤i<h, so length ah+1 suffices. If a nonzero even difference has proper support S, each full cycle reads its cut, of size at least two, and the base reads contribute |S|≥2. If S is the whole cycle, the base reads alone give h≥d. Thus distance is at least d.

Write d=2a+3 in the odd case, a≥1. Add to the preceding bank one more copy of the edges starting at indices i≡0,1 mod 4, using next-row positions ah+i. The largest required index is (a+1)h−3, so physical lane length (a+1)h−1 suffices. A proper even support of size at least four already gives 4+2a>d. Two nonadjacent flips have four boundary edges, so their distance is at least 2+4a≥d. For two adjacent flips at i,i+1, the only two boundary edges start at i−1 and i+1; their indices differ by two, so exactly one receives the extra check. They give exactly d. This is the marked two-pair cut rather than the deeper Gray-address mechanism.

In the concrete h=8, d=5 case, read (25,0..7), (26,0..7), (26,8), (26,9), (26,12), (26,13), with zero-based positions. This answers the two-row depth tradeoff, not the open unrestricted adaptive two-lie budget.

## The systematic two-lie depth ladder on the eight-phase fibre

Keeping all eight original phases, the optimal fixed total at relative depths 1,2,3,4,5,6 is respectively **20,18,17,17,16,16** in the fifteen-cell lane. At lengths restricted to the first eight cells it is impossible at depth 1, then **18,17,17,16,16**. This independently reproduces [the sharp depth-30 systematic optimum](https://github.com/eliottcassidy2000/math/blob/4f8237638b44806df4f3f8b416911ca01c19af88/research/cauchy-gilbreath-depth25-systematic-two-lie-sixteen-depth30.md) and gives the intermediate costs.

For these finite searches a check at (s,k) has phase support k+j mod 8 over j submasks of s. Complementary masks are equivalent on even differences, but two actual cells of equivalent type remain two reports. The original bank gives a head start of two on two-flip words and four on four-flip words. Thus every pair must see three extra hits and every four-set one; heavier differences are automatic. Copies of any mask type after the third are redundant. The replay tracks coverage of pair requirements in three bitsets and of the four-set requirements in three words. It sweeps the number of extras upward. Starting the sweep at seven is justified by the elementary nonexistence of a linear [14,7,5] code: extend by the parity bit to length 15 and distance at least 6. The three-error sphere bound prohibits distance 7, so there is a weight-six word. Restrict the code off its support; the kernel is exactly its span, and using either lift differing by that word shows residual distance at least three. This would give 64 words of length nine at distance three, impossible since 64·10>512.

```js
function fast(L,dep){
 const h=8,R=new Map,pop=x=>{let z=0;while(x){x&=x-1;z++}return z};
 for(let s=0;s<=dep;s++)for(let k=0;k+s<L;k++){if(s===0&&k<h)continue;let m=0;for(let u=s;;u=(u-1)&s){m^=1<<((k+u)%h);if(!u)break}m=Math.min(m,255^m);if(m){if(!R.has(m))R.set(m,[]);R.get(m).push([s,k]);}}
 const D2=[],D4=[];
 for(let x=1;x<256;x++){let t=pop(x);if(t===2)D2.push(x);if(t===4)D4.push(x);}
 const mask=(A,m)=>A.reduce((v,d,i)=>v|((pop(d&m)&1)<<i),0);
 const Q=[...R].map(([m,c])=>[mask(D2,m),mask(D4.slice(0,32),m),mask(D4.slice(32,64),m),mask(D4.slice(64),m),c]);
 const FULL=(1<<28)-1,T=Q.length,u1=Array(T+1).fill(0),u2=u1.slice(),u3=u1.slice(),a0=u1.slice(),a1=u1.slice(),a2=u1.slice();
 for(let i=T-1;i>=0;i--){let [d,e,f,g,c]=Q[i];
  u1[i]=u1[i+1];u2[i]=u2[i+1];u3[i]=u3[i+1];
  for(let j=0;j<Math.min(3,c.length);j++){u3[i]|=u2[i]&d;u2[i]|=u1[i]&d;u1[i]|=d}
  a0[i]=a0[i+1]|e;a1[i]=a1[i+1]|f;a2[i]=a2[i+1]|g;
 }
 let out=null,trace=[],vis=0;
 function go(i,left,b1,b2,b3,c0,c1,c2){
  vis++;
  if(left===0){
   if(b3===FULL&&c0===-1&&c1===-1&&c2===63){out=trace.slice();return true;}return false;}
  if(i===T)return false;
  if(((b3|u3[i]|(b2&u1[i])|(b1&u2[i]))!==FULL)||(c0|a0[i])!==-1||(c1|a1[i])!==-1||(c2|a2[i])!==63)return false;
  if(left===1&&((b2!==FULL)||pop((~b3)&FULL)>16))return false;
  if(left===2&&b1!==FULL)return false;
  const [d,e,f,g,C]=Q[i];
  if(go(i+1,left,b1,b2,b3,c0,c1,c2))return true;
  const m=Math.min(3,C.length,left);
  for(let j=1;j<=m;j++){trace.push(C[j-1]);b3|=b2&d;b2|=b1&d;b1|=d;if(go(i+1,left-j,b1,b2,b3,c0|e,c1|f,c2|g))return true;}
  trace.length-=m;return false;
 }
 for(let q=7;q<=16;q++)if(go(0,q,0,0,0,0,0,0))return {q,out,vis};
 return {q:null,vis};
}
for(const L of [8,15])for(let d=1;d<=6;d++)console.log(L,d,fast(L,d));
```
All conclusions concern readout of the phase word, not the integer heights or the leading Gilbreath wall.
