# The unique missed offset at ceiling 149 is not forced

For the [span-498 mod-seven tent](https://github.com/eliottcassidy2000/math/blob/325e13eb8ae728d9b26f46172abe645a76da492e/research/gilbreath-mod-seven-span-498-exact-blocker-ceiling-151.md), the maximum number of skipped labels covered by blockers through 149 is 231 out of 232. The one remaining skipped label need not be at actual offset 80, even in the same orientation.

Start with the [ceiling-151 certificate](https://github.com/eliottcassidy2000/math/blob/dbe27d6113a306cecaffebc2d84a7cd645b9753a/research/gilbreath-mod-seven-span-498-blocker-ceiling-151.md) and delete the prime 151. Its residual half-offset is 40. Change the safe residue at 113 from 43 to 40. This covers 40 and uncovers only 43, so the actual offset is now 86. The two are not a reflected pair (reflection sends 80 to 418).

In fact changing at most two of the 34 remaining named residue assignments gives **exactly eight** possible single holes in this neighborhood, with half-offsets
```
40, 43, 58, 79, 85, 154, 175, 220.
```
Witnesses list the changed primes and new half-offset residues (a row p:a means entrance congruent to −2a mod p).
```
40: no change
43: 113:40
58: 107:40
79: 89:58, 107:40
85: 83:40
154: 101:58, 107:40
175: 127:40
220: 83:40, 97:85
```
The replay visits every choice of zero, one, or two changed primes. The unchanged primes fix a residual bitset. For each changed prime, try all safe residues other than its old residue; residues inducing the same residual set are interchangeable for the remaining choices. Keep exactly one uncovered offset. This establishes the neighborhood census, **not** the full list over arbitrary changes. Every listed local cover remains optimal by the existing ceiling-149 exclusion. No marked prime occurrence is asserted.

```js
const R=[[3,2],[5,2],[7,6],[11,4],[13,3],[17,12],[19,12],[23,6],[29,22],[31,11],[37,19],[41,33],[43,21],[47,10],[53,25],[59,49],[61,30],[67,28],[71,1],[73,32],[79,45],[83,2],[89,79],[97,26],[101,53],[103,60],[107,58],[109,99],[113,43],[127,48],[131,100],[137,106],[139,66],[149,61],[151,40]];
const O=[0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249];
const U=Array.from({length:250},(_,i)=>i).filter(i=>!O.includes(i));
const hit=(x,[p,a])=>x%p===a;

R.pop();const masks=R.map(([p])=>Array.from({length:p},(_,a)=>O.some(x=>x%p===a)?null:U.reduce((m,x,i)=>m|(x%p===a?1n<<BigInt(i):0n),0n)));
const full=(1n<<BigInt(U.length))-1n, ans=new Map();
function scan(B,depth,start){if(depth===0){
 let rem=full;R.forEach(([p,a],i)=>{if(!B.includes(i))rem&=~masks[i][a];});
 const opts=B.map(i=>masks[i].flatMap((m,a)=>m===null||a===R[i][1]?[]:[[a,rem&m]]));
 function go(j,left,A){
  if(j===B.length){if(left!==0n&&(left&(left-1n))===0n){const y=U[left.toString(2).length-1];if(!ans.has(y))ans.set(y,A.map((b,k)=>[R[B[k]][0],b]));}return;}
  const m=new Map();for(const [a,z] of opts[j]){let v=left&~z;if(!m.has(v))m.set(v,a);}for(const [v,a] of m)go(j+1,v,A.concat(a));
 }go(0,rem,[]);return;
 }
 for(let i=start;i<=R.length-depth;i++)scan([...B,i],depth-1,i+1);
}
scan([],0,0);scan([],1,0);scan([],2,0);
const out=[...ans].sort((a,b)=>a[0]-b[0]);
if(String(out.map(x=>x[0]))!=="40,43,58,79,85,154,175,220")throw Error("local case list");
```
