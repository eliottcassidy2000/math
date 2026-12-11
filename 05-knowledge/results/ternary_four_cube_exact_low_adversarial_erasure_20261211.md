# Exact low-erasure banks in the ordinary ternary four-cube

This complements [Euler's high-erasure frontier](https://app.slack.com/archives/C0CR5PHT4LR/p1797030193318359), using the same projective-plane and spanning-three-arm-star description of bad sets of at least six surviving normals.

For t=0,...,7 adversarial erasures, the minimum distinct bank sizes are exactly

    t:       0  1  2  3  4  5  6  7
    minimum: 6  7  9 10 12 13 14 15.

This is a finite-exact proof, not a greedy estimate. For any bank with s>=6 survivors, it is enough and necessary that its intersection with each bad container is at most s−1. The maximum bank size with container cap five is exactly seven. With cap six it is exactly ten. With cap seven an explicit fifteen-normal bank suffices (its maximum is not claimed here). Any subset inherits the cap. Together with the rank bound forbidding five survivors these three facts prove the table.

## Exhaustive upper checks at caps five and six

A feasible bank larger than its container cap spans all four coordinates (a nonspanning bank would be inside a projective plane). Therefore it contains four independent normals, which can be sent to the four coordinate axes by a projective change of frame. All containers are preserved by that change. Fix those four points and branch over the other thirty-six in increasing order, maintaining the occupancy of all containers. When one reaches its cap, remove every unused point in it from this branch. This cannot remove a feasible extension; the increasing order enumerates each remaining possible set exactly once. The two claimed impossibilities have 1037 and 89524 visited search nodes. The actual lower banks and the entire geometry-based deterministic replay follow.


```js

const pts=[];for(let t=1;t<81;t++){let x=Array.from({length:4},(_,i)=>Math.floor(t/3**i)%3);if(x.find(z=>z)===1)pts.push(x);}
const key=x=>x.reduce((s,z,i)=>s+z*3**i,0);
const idx=new Map(pts.map((x,i)=>[key(x),i]));
const norm=x=>{const a=x.find(z=>z);return x.map(t=>t*a%3);};
const P=pts.map(v=>pts.reduce((s,x,i)=>v.reduce((a,z,j)=>a+z*x[j],0)%3?s:s|(1n<<BigInt(i)),0n));
const stars=new Set();
for(let i=0;i<40;i++){
 const x=pts[i],lines=new Set();
 for(let j=0;j<40;j++)if(i!==j){
  const y=pts[j],points=[i,j,...[1,2].map(a=>idx.get(key(norm(x.map((z,k)=>(z+a*y[k])%3)))))];
  lines.add(points.reduce((s,k)=>s|(1n<<BigInt(k)),0n));
 }
 const L=[...lines];
 for(let a=0;a<L.length;a++)for(let b=a+1;b<L.length;b++)for(let c=b+1;c<L.length;c++){
  const z=L[a]|L[b]|L[c];if(!P.some(p=>(z&p)===z))stars.add(z);
 }
}
const containers=[...P,...stars].map(m=>Array.from({length:40},(_,i)=>i).filter(i=>(m&(1n<<BigInt(i)))!==0n));

const m=containers.map(L=>L.reduce((v,j)=>v|(1n<<BigInt(j)),0n));
const I=pts.map((x,i)=>containers.flatMap((L,j)=>L.includes(i)?[j]:[]));
const axes=pts.flatMap((x,i)=>x.filter(Boolean).length===1?[i]:[]);
function go(cap,target){
 const occ=new Uint8Array(m.length);
 const H=new Map(pts.map((_,i)=>[1n<<BigInt(i),i]));
 let cand=(1n<<40n)-1n,nodes=0;
 for(const i of axes){cand&=~(1n<<BigInt(i));for(const j of I[i])if(++occ[j]===cap)cand&=~m[j];}
 function pop(x){let n=0;while(x){n++;x&=x-1n;}return n;}
 function dfs(x,s){
   nodes++;if(!s)return true;if(pop(x)<s)return false;
   while(x){const bit=x&-x;x^=bit;const i=H.get(bit);let y=x;
     for(const j of I[i])if(++occ[j]===cap)y&=~m[j];
     if(dfs(y,s-1))return true;
     for(const j of I[i])--occ[j];
     if(pop(x)<s)break;
   }
   return false;
 }
 return [dfs(cand,target-4),nodes];
}
const wins=[[5,7,["1111","1112","1212","1012","1201","1122","1200"]],[6,10,["1201","1020","1022","1100","1002","0120","0100","1121","1001","1212"]],[7,15,["1012","1000","1002","1020","1212","0102","1010","0111","0122","0100","0012","0121","1111","1120","1100"]]];

for(const [c,n,v] of wins){
 const a=new Set(v);
 if(a.size!==n||containers.some(L=>L.filter(i=>a.has(pts[i].join(""))).length>c))throw Error("witness");
}
if(go(5,8).join()!=="false,1037"||go(6,11).join()!=="false,89524")throw Error("search");

```
