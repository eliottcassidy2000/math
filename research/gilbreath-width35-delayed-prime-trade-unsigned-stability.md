# Sharp unsigned stability range of the width-35 delayed prime trade

Take the two fixed [consecutive-prime windows for the fifth-append parity trade](https://github.com/eliottcassidy2000/abstract-structures/blob/f9e7129714891a0ee3bf1ba3d22ecd31bb7b8896/abstract-concepts/gilbreath-width35-delayed-product-trade-on-consecutive-primes.md). The universal Lucas result is that equal append parities give equal tip parities through append 4 and different ones at append 5. The following determines when that also controls the **integer tips** for all common hypothetical gap words under an amplitude bound.

There are two different tests: exact equality of the tips at each of the first four appends, and the stronger requirement that **both tips stay binary through five appends**. The upper bound is imposed on every appended positive half-gap. “Wheel through \(p\)” additionally filters out probes whose cumulative offsets yield a multiple of any odd prime at most \(p\) at **either** fixed old endpoint. These checks concern candidate endpoint primes, not the intervening composites or literal consecutiveness of the new words.

| Filter on common append words | Largest uniform bound for equal tips through 4 | First failure, gaps and final tips | Largest uniform bound for binary tips through 5 | First failure, gaps and final tips |
|---|---:|:---|---:|:---|
| None | 19 | (20,20,20,1) gives (3,1) | 18 | (17,18,19,19,1) gives (2,1) |
| Wheel through 3 | 20 | (21,20,21,1) gives (3,1) | 20 | (11,6,3,1,21) gives (2,1) |
| Wheel through 7 | 22 | (21,21,23,1) gives (2,0) | 22 | (21,21,23,1) gives (2,0) |
| Wheel through 13 | 22 | (21,21,23,1) gives (2,0) | 22 | (21,21,23,1) gives (2,0) |

In particular the fifth-append separation is literally \(0\) versus \(1\) for every common word in the ceiling-18 box, not just a parity mismatch. This also holds for **two different words** in that unfiltered box if their appended parities match: binary output was proved on each fixed old edge by testing every word, and the parity coupling then handles the two-word comparison. The distinction is sharp. At bound 19 there is an unfiltered common word whose fifth tips differ but are not both binary, while the first four tips still agree for every word. At bound 20, there is already a discrepancy at the fourth **unsigned** tip despite equality of its parity.

## Exhaustive certificate

For the reconstructed old right edges below, the literal append update is \(b_0=g,\ b_{j+1}=|b_j-a_j|\). The code recursively inspects every permitted prefix in the smaller box. Testing prefixes includes short failures even if no legal continuation of them would attain full length. For each first larger box the code checks a real witness for the stated *hypothetical* policy. The first sieve uses the literal old endpoints 51934189 and 116331739. A prime gap of 40 twice in a row already visits every residue mod 3, so the unrestricted fourth-tip witness is not eligible on that wheel.

~~~js
const A=[[19,4,3,0,1,1,2,1,1,1,0,1,0,1,1,0,1,1,0,1,1,1,1,0,0,1,0,0,1,1,0,0,0,1,1],[13,10,9,9,5,1,2,2,1,0,0,5,0,2,1,2,1,0,0,1,1,0,0,1,0,1,1,1,1,1,0,0,0,1,1]],ends=[51934189,116331739];
function run(B,R,onlyBinary=false,P=[]){
 const okay=Uint8Array.from({length:B*R+1},(_,s)=>ends.every(x=>P.every(p=>(x+2*s)%p!==0)));
 const arr=A.map(a=>[Int16Array.from(a),...Array.from({length:R},(_,t)=>new Int16Array(a.length+t+1))]);
 const w=new Int16Array(R);let visits=0;
 function go(d,offset){const pre=arr[0][d],next=arr[0][d+1],other=arr[1][d],no=arr[1][d+1],n=pre.length;
  for(let g=1;g<=B;g++){
   if(!okay[offset+g])continue;
   w[d]=g;let x=g,y=g;next[0]=no[0]=g;
   for(let i=0;i<n;i++){x=Math.abs(x-pre[i]);y=Math.abs(y-other[i]);next[i+1]=x;no[i+1]=y;}
   visits++;
   if(onlyBinary?(x>1||y>1):x!==y)return [Array.from(w.slice(0,d+1)),[x,y]];
   if(d+1<R){let q=go(d+1,offset+g);if(q)return q;}
  }
  return null;
 }
 const wtn=go(0,0);return [B,R,wtn,visits];
}
const cases=[
 [[],19,4,false,null],
 [[],20,4,false,[[20,20,20,1],[3,1]]],
 [[],18,5,true,null],
 [[],19,5,true,[[17,18,19,19,1],[2,1]]],
 [[3],20,4,false,null],
 [[3],21,4,false,[[21,20,21,1],[3,1]]],
 [[3],20,5,true,null],
 [[3],21,5,true,[[11,6,3,1,21],[2,1]]],
 [[3,5,7],22,4,false,null],
 [[3,5,7],23,4,false,[[21,21,23,1],[2,0]]],
 [[3,5,7],22,5,true,null],
 [[3,5,7],23,5,true,[[21,21,23,1],[2,0]]],
 [[3,5,7,11,13],22,4,false,null],
 [[3,5,7,11,13],23,4,false,[[21,21,23,1],[2,0]]],
 [[3,5,7,11,13],22,5,true,null],
 [[3,5,7,11,13],23,5,true,[[21,21,23,1],[2,0]]]
];
for(const [P,B,R,m,witness] of cases){
 const v=run(B,R,m,P);
 if(JSON.stringify(v[2])!==JSON.stringify(witness))throw Error(JSON.stringify([P,B,v,witness]));
}
console.log("16 exact cases verified");
~~~
