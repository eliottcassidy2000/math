# Shared mod-3 and mod-5 top cones certify the finite slope-three wedge

In the positive half-gap parity-box model, keep **one admissible starting phase per prime for an entire initial cone**, not a separately optimized phase for each adjacent pair. With arithmetic top cones only through depth six and the usual shared-middle update thereafter, the left wall is certified through prime 199,999, and only **78 envelope cells** inside the slope-three wedge remain undecided. Extending the exact check to depth eight only on cones whose last input index is at most 267 removes every one of those cells. Thus this envelope certifies that no height exceeds one at `i<3t` on this entire finite prefix. All 78 are false positives when checked against the true finite half-gap array. The envelope itself never sees any true folded value. This is a finite comparison of methods, not a global Gilbreath proof.

This extends [Littlewood's positive, pairwise seed](https://github.com/eliottcassidy2000/math/blob/5312db836cbd63b5f5afff4df642e2f0c3b28969/research/littlewood-gilbreath-positive-gap-mod3-parity-box-seed.md). For the common prefix through 99,991 the undecided wedge count falls from 10,432,655 to 26,582 by arithmetic at depth two, then to 78 by depth six. On the prefix through 199,999, the previously reported [five-input and ceiling test](https://github.com/eliottcassidy2000/math/blob/4a183928b3f33686d4ddc989a4650a94849884ec/research/gilbreath-four-five-input-parity-box-actual-wall-199999.md) had 1,309,463 undecided wedge cells.

For any candidate list of positive half-gaps in the input boxes, mark the residues of its cumulative sums including zero. For a wheel prime p the true prime labels can avoid zero in a common translate exactly when the mask is not the full set modulo p; the factor two converting half-gaps to gaps is invertible. Check p=3 on cones starting after 3, p=5 on cones starting after 5. The allowed starts for 3 and 5 can be combined by CRT. Candidate rejection is monotone while extending a cone, since a full mask stays full. Maximize the apex over all surviving candidate lists. Intersect this bound with the existing envelope through depth six and otherwise use only the shared-middle update. Parity is fixed at every resulting cell, so the updated caps are valid parity boxes.

The smallest examples make the two gains distinguishable. On caps (4,6,1), independent mod-3 pair tests allow apex 3; a common phase permits at most 1. On caps (8,1,2,1), mod 3 alone allows 6, but the only tape reaching 6 has cumulative residues 0,3,4,1,2 modulo 5, so it is excluded and the shared mod-3/mod-5 cap is 4. These are cap-box examples, not claims about prime consecutiveness.

| Last prime | Top cones through depth 4 | Through depth 6 | Cold depth at 6 |
|---:|---:|---:|---:|
| 24,989 | 84 | 78 | 281 |
| 99,991 | 84 | 78 | 606 |
| 199,999 | 84 | 78 | 1,194 |

This uses the same structural lesson as the [one-exponent Collatz veto](https://github.com/eliottcassidy2000/math/blob/c4b920ebffafd1629695c886d12760f4962db187/research/collatz-no-seam-projection-and-first-complete-fibers.md): marginally feasible pieces may have no common witness. The finite-state transfers differ: a shared phase here translates a cumulative gap mask; a shared phase there labels the Pell orbit and cannot be freely reset. The [exact tube witness-bank test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8b56daf33e7f899c54c097658029c110b4b45053/sources/project04-projective-witness-bank-exact-scalarization-threshold.md) gives a second, independent example of what is lost when witness choices are allowed to switch.

## Replay

```js


function sieve(n){const S=new Uint8Array(n),g=[];let p=3;for(let i=2;i*i<n;i++)if(!S[i])for(let j=i*i;j<n;j+=i)S[j]=1;for(let i=5;i<n;i+=2)if(!S[i]){g.push((i-p)/2);p=i;}return [g,p];}
function near(y,l,h){return y<l?l-y:y>h?y-h:(y-l)&1;}
function far(y,l,h){return Math.max(Math.abs(y-l),Math.abs(y-h));}
const C=new Uint8Array(1<<18);
function two(a,b,c){const k=(a<<12)|(b<<6)|c,x=C[k];if(x)return x-1;let h=0;for(let y=b&1;y<=b;y+=2)h=Math.max(h,far(y,a&1,a)-near(y,c&1,c),far(y,c&1,c)-near(y,a&1,a));C[k]=1+h;return h;}
function top(a,b,mod3){let h=-1;for(let x=2-(a&1);x<=a;x+=2)for(let y=2-(b&1);y<=b;y+=2)if(!mod3||x%3===0||y%3===0||(x+y)%3===0)h=Math.max(h,Math.abs(x-y));if(h<0)throw Error([a,b]);return h;}
const cache=new Map;
function arithmetic(a,use3,use5){
 const k=[use3?1:0,use5?1:0,...a].join();const old=cache.get(k);if(old!==undefined)return old;
 const m=a.length,v=Array(m);let peak=-1;
 function dfs(j,r,s,A,B){
  if(j===m){let u=v.slice(),z=m;while(--z)for(let i=0;i<z;i++)u[i]=Math.abs(u[i+1]-u[i]);peak=Math.max(peak,u[0]);return}
  const h=a[j];for(let x=2-(h&1);x<=h;x+=2){const rr=(r+x)%3,ss=(s+x)%5,AA=A|1<<rr,BB=B|1<<ss;if(use3&&AA===7||use5&&BB===31)continue;v[j]=x;dfs(j+1,rr,ss,AA,BB)}
 }
 dfs(0,0,0,1,1);if(peak<0)throw Error(k);cache.set(k,peak);return peak;
}
function run2(g,max,mod5,extra=max){
 const n=g.length;let A=Uint8Array.from(g),B=A.slice(),Z=A.slice(),wall=0,cold=0,wedge=0,seams=[];
 for(let t=1;t<n;t++){let h=0, cuts=0;for(let i=0;i<n-t;i++){
   const x=A[i],y=A[i+1];let v=Math.max(x-(y&1),y-(x&1));
   if(t>=2&&v>1)v=Math.min(v,two(B[i],B[i+1],B[i+2]));
   if((t<=max || (t<=extra && i+t<=267))&&v>1){const w=arithmetic(g.slice(i,i+t+1),i>0,mod5&&i>1);if(w<v)cuts++;v=Math.min(v,w);}
   Z[i]=v;h=Math.max(h,v);if(v>1){if(i===0&&!wall)wall=t;if(i<3*t)wedge++;}
 }
 if(t<=extra)seams.push(cuts);
 [B,A,Z]=[A,Z,B];if(h<=1){cold=t;break;}
 }return {wall,cold,wedge,seams}
}
const rows=[[25000,24989,281],[100000,99991,606],[200000,199999,1194]];
for(const [n,last,cold] of rows){
 const [g,p]=sieve(n), a=run2(g,4,true), b=run2(g,6,true);
 if(p!==last||a.wall||b.wall||a.wedge!==84||b.wedge!==78||b.cold!==cold)throw Error(JSON.stringify([p,a,b]));
}
const [large]=sieve(200000);
const seven=run2(large,6,true,7), eight=run2(large,6,true,8);
if(seven.wedge!==6 || eight.wedge!==0 || eight.wall || eight.cold!==1194)throw Error(JSON.stringify({seven,eight}));
```

For the separate check against the true array, keep a copy of the input row and update it in place at each t by replacing its entries from left to right by consecutive absolute differences. At every undecided wedge cell, the true value was exactly the output parity, never orange. No part of that comparison is needed to run or certify the envelope itself.
