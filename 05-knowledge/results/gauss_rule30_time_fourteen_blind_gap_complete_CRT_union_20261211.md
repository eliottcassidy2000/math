# The full Rule 30 blind-gap union through time period fourteen

Adding all time-14 tapes to the [through-13 union](gauss_rule30_time_thirteen_blind_gap_CRT_union_20261211.md) adds exactly these classes (before overlapping with older families):

* **±27, ±37 modulo 92**, also found constructively in [Kaczynski's tape witnesses](kaczynski_rule30_period14_rim_gaps_27_37_mod92_20261211.md);
* **±3211 modulo 16744**;
* **±14057 modulo 30268**.

The exact density becomes **35210593277/52065873145**, about **67.6270%**, up from 64.5271%. The last two families come from mixed spatial periods 644/728 and 644/1316 respectively. These classes concern periodic ambiguity, not ultimate recovery of a finite seed.

## Complete all-space scan and residue compression

Use the common-shift difference-set search from the time-13 calculation. A temporal period of 14 gives 268,435,456 possible pair states, and the two-bit traversal finds 18 spatial cycles:
`1, 2, 14, 15 (seven cycles), 28, 84 (two), 644 (two), 728 (two), 1316`.

The uncompressed nonempty moduli are 2, 15, 644, 728, 1316, 1932, 3948, 9660, 10920, 16744, 30268, 34216. After dropping the even gaps, gaps divisible by 7 or 15, and subfamilies contained in another new family, only three odd residue rows matter. The odd classes at modulus 644 together with the already-covered multiples of 7 collapse to the four classes modulo 92. The modulus 9660 contributes none beyond earlier rows, and the mixed 16744 row loses all but the two signs of 3211. The replay checks full equality of the raw and reduced descriptions across the entire time-14 common period of 11,804,520, ignoring only the older even, 7, and 15 witnesses. Thus no blind gaps are missed by keeping only the short list.

For the exact full density, the older through-12 period is 4,654,650. The time-13 extras require 41 and 53; the time-14 extras require 23 and 47 and two additional powers of 2. Conditional on the old residue modulo 2730, the new coordinates for 13 and 14 are independent in the CRT count. The common period is 43,735,333,441,800, of which 29,576,898,352,680 residues are covered. The replay computes this without scanning that enormous period.

Each qualifying periodic pair has a hidden discrepancy at **every** tick somewhere in the strip. It therefore yields the same `D−1` finite-rim lower bound with known common lower rim as in the time-13 note. The present result does not bound which other gaps will become blind at larger times.

## Exact replay

```js
function cycles(p){
 const P=1<<p,M=P-1,N=P*P, seen=new Uint8Array(N>>>2),C=[];
 const step=v=>{const a=v>>p,b=v&M,shift=(a>>1)|((a&1)<<(p-1));return ((shift^(a|b))<<p)|a;};
 const val=x=>(seen[x>>2]>>((x&3)*2))&3;
 const mark=(x,t)=>{seen[x>>2]|=t<<((x&3)*2)};
 for(let v=0;v<N;v++)if(!val(v)){
  let x=v;while(!val(x)){mark(x,1);x=step(x)}
  if(val(x)===1){const a=[];let y=x;do{a.push(y>>p);y=step(y)}while(y!==x);C.push(a.reverse())}
  x=v;while(val(x)===1){mark(x,2);x=step(x)}
 }
 return C;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function residues(C){
 const M=new Map(), stats=[];
 for(let u=0;u<C.length;u++)for(let v=0;v<=u;v++){
  const a=C[u],b=C[v],n=a.length,m=b.length,g=gcd(n,m),l=n/g*m;
  for(let c=Number(u===v);c<g;c++){
   const eq=[];
   for(let x=0;x<l;x++)if(a[x%n]===b[(x+c)%m]){
    if(a[(x+1)%n]===b[(x+c+1)%m])throw Error("distinct backward states");
    eq.push(x);
   }
   if(!eq.length)continue;
   if(!M.has(l))M.set(l,new Set());
   const set=M.get(l);for(const x of eq)for(const y of eq)set.add((x-y+l)%l);
   stats.push([n,m,c,eq.length]);
  }
 }
 return {classes:[...M].map(([m,a])=>[m,[...a].sort((x,y)=>x-y)]).sort((a,b)=>a[0]-b[0]),stats};
}

const C=cycles(14), report=residues(C).classes;
if(JSON.stringify(C.map(x=>x.length).sort((a,b)=>a-b))!==JSON.stringify([1,2,14,15,15,15,15,15,15,15,28,84,84,644,644,728,728,1316]))throw Error("cycles");
const raw=report.map(([m,R])=>{const a=new Uint8Array(m);for(const r of R)a[r]=1;return [m,a]});
const A=[[92,[27,37,55,65]],[16744,[3211,13533]],[30268,[14057,16211]]];
const add14=x=>A.some(([m,a])=>a.includes(x%m));
const older=x=>x%2===0||x%7===0||x%15===0||x%25===0||x%31===0||
 [13,62].includes(x%75)||[182,1571,1753,1822,2004,3393].includes(x%3575);
const supp13=[682,1101,1598,2312,2699,2994,3959,3986,4641,5557,6239,6298,6658,6953,6980,7340,8551,9652,10939,12537,13638];
const add13=x=>x%41===0||[3205,3685].includes(x%6890)||
 supp13.includes(Math.min(x%28249,28249-(x%28249)));
const P=4654650,B=2730,E=2173,F=4324;let checked=0;
for(let x=0;x<B*F;x++){
 if(x%2===0||x%7===0||x%15===0)continue;
 if(raw.some(([m,R])=>R[x%m])!==add14(x))throw Error("compression");
 checked++;
}
const miss=Array(B).fill(0),k13=Array(130).fill(0);let bad=0;
for(let x=0;x<P;x++)if(!older(x))miss[x%B]++;
for(let r=0;r<130;r++)for(let y=0;y<E;y++)if(!add13(r+130*y))k13[r]++;
for(let r=0;r<B;r++)if(miss[r]){let left=0;for(let y=0;y<F;y++)if(!add14(r+B*y))left++;bad+=miss[r]*k13[r%130]*left;}
const T=P*E*F,n=T-bad,g=gcd(n,T);
if(T!==43735333441800||n!==29576898352680)throw Error("density");
console.log({checked,cycles:C.length,pairStates:1<<28,density:[n/g,T/g]});
```
