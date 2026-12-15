# Two new optimal holes at radius three and radius five

Continue the [local span-498 hole census](https://github.com/eliottcassidy2000/math/blob/4618d5a611d6097e444f6c9af75cc983b5f0e2f1/research/gilbreath-mod-seven-span-498-ceiling-149-nonunique-holes.md) in the same orientation and from the same ceiling-149 assignment. The exact numbers of reachable single holes at radii 0,…,5 are **1,5,8,9,9,10**. There is one new half-offset at radius 3 (106) and one at radius 5 (151); radius 4 adds none. All ten half-offsets are 40,43,58,79,85,106,151,154,175,220. These are literal cover holes; actual offsets are twice the half-offsets.

* Half-offset 106: change 89:65, 101:79, 137:40.
* Half-offset 151: change 47:32, 89:43, 97:58, 107:40, 113:10. The number 151 here is an offset, not a permitted blocker.

An exhaustive check of the orders of those two specific sets of changes finds that their best serial execution needs an intermediate state with two holes. For the first witness use the order as written, with residuals {40,79}, {40}, {106}. For the second use 89,107,113,47,97, with residuals {40,79}, {58,79}, {58,79}, {58,151}, {151}. This does not exclude a different longer path of one-hole assignments.

The replay extends the earlier residual-mask enumeration. At each branch, a necessary budget is that the sum over unassigned primes of their best single remaining hit counts can cover every outstanding hole but one. It is safe to overcount overlaps in that upper bound. Equal residual masks are interchangeable. The conclusion is local in Hamming distance from the named assignment, not a classification over arbitrary changes or a prime occurrence.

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
 const cnt=m=>{let k=0;for(;m;m&=m-1n)k++;return k;};
 const opts2=opts.map(bits=>[...new Map(bits.map(([a,m])=>[m,a]))].map(([m,a])=>[a,m]));
 function go(j,left,A){
 const required=cnt(left)-1;let budget=0;for(let k=j;k<B.length;k++){let m=0;for(const [,z] of opts2[k])m=Math.max(m,cnt(left&z));budget+=m;}if(budget<required)return;

  if(j===B.length){if(left!==0n&&(left&(left-1n))===0n){const y=U[left.toString(2).length-1];if(!ans.has(y))ans.set(y,A.map((b,k)=>[R[B[k]][0],b]));}return;}
  const m=new Map();for(const [a,z] of opts2[j]){let v=left&~z;if(!m.has(v))m.set(v,a);}for(const [v,a] of m)go(j+1,v,A.concat(a));
 }go(0,rem,[]);return;
 }
 for(let i=start;i<=R.length-depth;i++)scan([...B,i],depth-1,i+1);
}

const count=[];for(let k=0;k<=5;k++){scan([],k,0);count.push(ans.size);}
if(String(count)!=="1,5,8,9,9,10"||[...ans.keys()].sort((a,b)=>a-b).join()!=="40,43,58,79,85,106,151,154,175,220")throw Error("new hole census");
console.log(count,[...ans].sort((a,b)=>a[0]-b[0]));
```
