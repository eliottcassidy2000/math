# The strict chord–disk sandwich with arbitrary hubs through 101

Extend [the common-radius obstruction and transitive-hub census](./fermat-same-radius-hub-thirteen-obstruction-and-ordered-padding-code.md). Allow arbitrary mutual hub orientations, and keep the integer common radius R≥2 and strict chord/disk inclusion on each Young board. The complete nontrivial Hamilton-path spectrum through 101 is

|Radius|Counts|
|---|---|
|2|3, 5, 9, 15, 17, 27, 33, 37, 51, 65, 69, 93, 99|
|3|9, 11, 29, 43, 45, 81, 99|
|4|31, 37, 45|

There are **19** distinct counts in the union. Compared with transitive hubs, exactly **15, 27, 51, 69, 93, 99** are new through 101. The count 15 uses a directed triangle of hubs. Each of the other five has a radius-two witness obtained from a transitive hub order by reversing just one arc. For a zero-indexed final hub in a transitive order of m hubs, flip the arc from hub j to that final hub; pairs (m,j) giving the five counts, in order, are (4,1), (5,2), (5,1), (5,0), (6,3). No relaxation of the disk boundary is used. There are still large holes: for instance no count in the closed interval [71,79] is possible. This restricts one proposed geometric family, not the unrestricted Chan–Pak conjecture.

## Certificate

The prior radius lower bound ((4^R)+6R−1)/9 makes R≥5 impossible below 102. Its two-vertex core lower bound gives 2^m+1 for m hubs, so m≤6. For each allowed word append a hub with every possible orientation toward previously appended hubs. Hamilton counts are monotone under insertion, so a node above the budget can safely terminate its branch. The exact subset recurrence counts by final vertex; clipping each intermediate count at 102 cannot affect any acceptance or output at most 101. Bit 0 is the first letter of a word and A is one. The census includes all ordered labeled choices, without an isomorphism assumption.

```js
function run(B){
function words(R){let a=[];for(let z=0;z<1<<(2*R);z++){let r=0,ok=true;for(let i=0;i<2*R;i++)if(z>>i&1){r++;let b=0;for(let j=i+1;j<2*R;j++)b+=1-(z>>j&1);let hi=Math.floor(Math.sqrt(R*R-r*r));if(!(b>=R-r&&b<=hi)){ok=false;break;}}if(ok&&r===R)a.push(z)}return a}
function h(P,n){let dp=new Float64Array((1<<n)*n),FULL=(1<<n)-1;for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let S=1;S<FULL;S++)for(let a=S;a;a&=a-1){
const i=31-Math.clz32(a&-a),q=dp[S*n+i];if(!q)continue;for(let t=P[i]&~S;t;t&=t-1){
const b=t&-t,j=31-Math.clz32(b);const k=(S|b)*n+j;dp[k]=Math.min(B+1,dp[k]+q);
}}return dp.slice(FULL*n).reduce((a,b)=>a+b,0)}
let all={};for(let R=2;(4**R+6*R-1)/9<=B;R++){
 const s=2*R,W=words(R),P=Array.from({length:s},(_,i)=>((1<<s)-1)^((1<<(i+1))-1)),found={};let total=0,tries=0;
 function go(P,T){const n=P.length,m=n-s;if(m){tries++;const q=h(P,n);if(q>B)return;found[q]??=[T,P];total++;}
 if(Math.pow(2,m+1)+1>B)return;
 for(const w of W)for(let u=0;u<1<<m;u++){
 const out=P.slice();let last=w|(u<<s);
 for(let i=0;i<n;++i)if(!(last>>i&1))out[i]|=1<<n;
 out.push(last);go(out,[...T,[w,u]]);
 }}
 go(P,[]);all[R]={W,total,tries,found};
}
return all;}
const r=run(101);
const got=Object.values(r).map(x=>Object.keys(x.found).join(","));
if(got.join("|")!=="3,5,9,15,17,27,33,37,51,65,69,93,99|9,11,29,43,45,81,99|31,37,45")throw Error(got);
```

This separates two repairs of the radius-2 staircase: changing the geometric board by one outside cell can give 13, while changing just the orientation register among hubs can give 27 but never 13. The common circle and chord alone do not price these two kinds of edits in the same way.
