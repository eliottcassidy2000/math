# Twenty Gilbreath receipt anchors synchronize within 29 actual appends, one needs at least 51

Keep the complete ordered incoming parity edge and every last occurrence at or above each unsigned height, as in the [first touching-join audit](https://github.com/eliottcassidy2000/math/blob/6122a6410e9be6044752aaaab741512ac00faac5/research/weil-gilbreath-first-touching-join-twenty-append-synchronization.md). Use the same 21 genuine prime anchors and the certified tail bounds from the [two-register receipt audit](https://github.com/eliottcassidy2000/math/blob/5a1dd82248641590d03cfe46eac4f2a4b3884c95/research/hardy-gilbreath-two-register-handoff-21-prime-receipts.md). Give every allowed lift the same actual successive half-gaps. The first complete synchronization time is determined exactly for twenty anchors and is at most 29 at each of them. The remaining anchor, **1,965,289**, does not synchronize within 50 appends: a named lift and the genuine edge disagree at depth 65 at prime **1,965,973**, with values 2 versus 0.

| Start | First identical full edge, appends | Prime |
|---:|---:|---:|
| 299993 | 7 | 300109 |
| 353917 | 20 | 354149 |
| 408713 | 0 | 408713 |
| 463781 | 13 | 463919 |
| 525397 | 20 | 525649 |
| 606811 | 15 | 606997 |
| 679891 | 3 | 679909 |
| 928427 | 15 | 928637 |
| 1005679 | 21 | 1006087 |
| 1073383 | 17 | 1073603 |
| 1169029 | 0 | 1169029 |
| 1258871 | 12 | 1259033 |
| 1382039 | 29 | 1382527 |
| 1488239 | 21 | 1488607 |
| 1545007 | 12 | 1545127 |
| 1965289 | ≥51 | still different at 1965973 |
| 2075867 | 18 | 2076133 |
| 2247941 | 9 | 2248069 |
| 2735581 | 6 | 2735683 |
| 2847083 | 16 | 2847289 |
| 2993083 | 0 | 2993083 |

Zero means the initial parity and last-height data already determine the old edge. The outstanding lower bound is not an estimate of the eventual reset time. The supplied continuations are actual successive primes; the alternative old edges are integer lifts, not other verified consecutive-prime histories. The result does not make the summary autonomous and says nothing by itself about an all-prime gap cap.

## Sweep by depth rather than by complete lift

The old height at depth d has an independent domain D_d. If the last appearance of a height at least h is l_h, then the point at l_h must have value at least h, and points later than l_h must have value below h. Intersect all those inequalities with the specified parity, giving one parity interval at every depth. After l_2 every point is fixed by parity.

For future append half-gaps g_1,…,g_k, let C_j(d) be the height at depth d on the edge produced by append j. The whole vector at d=0 is just the supplied gaps. For each reachable vector at depth d and each x in D_d, carry it forward by

    C_1(d+1) = |C_1(d) - x|,
    C_j(d+1) = |C_j(d) - C_(j-1)(d)|        (2 <= j <= k).

Take a set, not a multiset, of the resulting vectors. It contains all and only feasible vectors: the old choice at depth d has not been used at any earlier depth, and all further effects of prior choices are through this state. For each append index j, mark it ambiguous if its coordinate varies at *any* depth. Once past l_2, a single common vector with all heights binary deterministically propagates through the rest of the known binary old tail. The first unmarked append index is the first equal full edge. This also certifies minimality; no representative can erase an already observed ambiguity at an earlier depth. The underlying difference recurrence is the one in [Odlyzko's original paper](https://doi.org/10.1090/S0025-5718-1993-1182247-7).

At 353,917 this uses at most **338 simultaneous carry vectors**, instead of enumerating 180,000 old lifts. At 1,382,039 it handles **3,221,225,472** possible old lifts with at most **115,669** simultaneous vectors and proves the exact time 29. At 2,075,867 the old-box size is **4,493,714,625,921,024** and the replay at its exact time 18 stays below 12,384 vectors. Keeping only a parallel interval for each cell is not exact: at 353,917 after the twentieth append, that relaxation still permits both 1 and 3 at depth 23, while the vector transfer gives just 1. The loss comes from treating adjacent carries, with common ancestors, as independent a second time.

The proof principle is the same as the [mixed collar continuation register](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/gilbreath-mixed-collar-minimal-continuation-state.md), but the retained state points across append times rather than along one full edge. This makes some enormous lift boxes tractable. It does not bound the required frontier size uniformly, and I have not removed the last anchor's obstruction.

## Exact replay

The finite code reconstructs the first 256 entries of every actual incoming edge via ordinary append recursion and uses the certified tail at these 21 anchors. The upper bound for omitted depths on each concluded exact run uses the singleton binary frontier, not an arbitrary truncation. The witness at 1,965,289 is verified at a named depth without needing any assumption on the omitted suffix. The routine uses integral arithmetic; vector hashes are exact strings of small integral heights.

```js
function exact(old,g,K,lim=100000){
const L=[];old.forEach((v,j)=>{for(let h=2;h<=v;h++)L[h]=j;});const hot=L[2]??-1;
const D=old.map((x,j)=>j>hot?[x]:Array.from({length:1+Math.max(...L.flatMap((k,h)=>k>=j?[h]:[]))},(_,y)=>y).filter(y=>(x-y)%2===0&&L.every((k,h)=>(j!==k||y>=h)&&(k>=j||y<h))));
if(D.every(x=>x.length===1))return {sync:0,peak:1,d:0};
let V=new Set([String.fromCharCode(...g.slice(0,K))]), varying=0n, peak=1;
const z=new Uint16Array(K), caps=Array.from({length:K},()=>new Set()), multiple=[];
for(let d=0;d<old.length;d++){
 let rep=V.values().next().value;
 for(const s of V)for(let j=0;j<K;j++)if(s.charCodeAt(j)!==rep.charCodeAt(j))varying|=1n<<BigInt(j);
 if(d>hot&&V.size===1&&Array.from(rep).every(x=>x.charCodeAt(0)<=1)){
   const ans=Array.from({length:K},(_,j)=>!(varying>>BigInt(j)&1n)).findIndex(Boolean);
   return {sync:ans<0?null:ans+1,peak,d};
 }
 const W=new Set();for(const s of V)for(const x of D[d]){
   z[0]=Math.abs(s.charCodeAt(0)-x);
   for(let j=1;j<K;j++)z[j]=Math.abs(s.charCodeAt(j)-s.charCodeAt(j-1));
   W.add(String.fromCharCode(...z));
   if(W.size>lim)return {peak:W.size,d,fail:"capacity"};
 }
 V=W;peak=Math.max(peak,V.size);
}
return {peak,fail:"tail"};
}
const data=[[299993,7],[353917,20],[408713,0],[463781,13],[525397,20],[606811,15],[679891,3],[928427,15],[1005679,21],[1073383,17],[1169029,0],[1258871,12],[1382039,29],[1488239,21],[1545007,12],[1965289,null],[2075867,18],[2247941,9],[2735581,6],[2847083,16],[2993083,0]];
const alt=[6,19,14,15,12,3,5,11,0,20,0,3,17,4,2,20,12,6,8,14,13,16,4,15,6,3,12,7,13,16,0,15,9,2,2,7,5,4,0,3,2,11,8,3,2,6,8,12,1,2,0,2,1,2,0,1,0,2,1,1,0,2,0,1,1,1,0,2,0,2,0,2,1,2,0,2,0,2];
const S=new Uint8Array(3000000),p=[];
for(let n=2;n<S.length;n++)if(!S[n]){
  if(n>2)p.push(n);
  if(n*n<S.length)for(let j=n*n;j<S.length;j+=n)S[j]=1;
}
const m=new Map(data),size=256;
let a=new Int16Array(size),b=new Int16Array(size);
for(let i=1;i<p.length;i++){
 b[0]=(p[i]-p[i-1])/2;
 for(let j=1;j<Math.min(i,size);j++)b[j]=Math.abs(b[j-1]-a[j-1]);
 [a,b]=[b,a];
 const n=p[i];if(!m.has(n))continue;
 const old=Array.from(a),K=m.get(n);
 const g=p.slice(i+1,i+Math.max(50,K)+1).map((x,j)=>(x-p[i+j])/2);
 if(K!==null){
  const u=exact(old,g,K||1,150000);
  if(u.sync!==K)throw Error(JSON.stringify([n,K,u]));
  console.log(n,K,u.peak,u.d,p[i+K]);
 }else{
  function last(e){const l=[];e.forEach((v,j)=>{for(let h=2;h<=v;h++)l[h]=j;});return l;}
  function step(e,gap){const q=[gap];for(let j=1;j<e.length;j++)q.push(Math.abs(q.at(-1)-e[j-1]));return q;}
  let t=old,w=alt.concat(old.slice(alt.length));
  if(w.some((v,j)=>(v^t[j])&1)||String(last(t))!==String(last(w)))throw Error("wrong conditioned lift");
  for(const gap of g){t=step(t,gap);w=step(w,gap);}
  if(p[i+50]!==1965973||t[65]!==0||w[65]!==2)throw Error("wrong witness");
  console.log(n,">=51","depth 65 differs at",p[i+50]);
 }
}

```
