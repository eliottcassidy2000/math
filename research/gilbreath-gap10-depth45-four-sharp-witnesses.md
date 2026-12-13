# Four all-wheel height-two witnesses at depth 45; an admissible enabling pivot

**Exact finite audit at raw gap cap ten.** [Hadamard's cap-ten binary upper bound at depth 46](https://github.com/eliottcassidy2000/math/commit/e0040eb529a85e426af519ca8388a5c07355db0b) and [his all-wheel depth-45 witness](https://github.com/eliottcassidy2000/math/commit/7afc1f5b973262041d35a0b2e5544298e8d52745) give an unconditional upper bound and conditional sharpness on consecutive primes via Dickson. This audit counts all sharp wheel types, rather than exhibiting a single one. It starts from Waller's 32-phase test and the atlas's [cap-ten all-wheel sharpness principle](https://github.com/eliottcassidy2000/abstract-structures/blob/5aaa1ee32d095d077f73ccac66a596df9e35c90d/concepts/guarded-computation/gilbreath-cap-ten-all-wheel-sharpness.md).

Rerun the paired-label enumeration at depth 45 and retain every height-two apex. Among the 323,812 parity-qualified named paths through the 19-wheel, 40 have height two. Normalize each by subtracting its first label. Of those 40 named paths, 36 hit every residue modulo 23. The other four survive *every* prime, by counting covered residues through 47. They are four distinct offsets up to translation, or exactly two types up to translation and reflection. No prime larger than 47 can be covered by 47 labels. Completeness is relative to the proved cap-10 phase condition after the independently established loss of height three at depth 31.

There is a compact description of all four. Use the list
```
0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,*,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292
```
with pivot *=78 or 82, then take either orientation about span 292. **The union using both pivot values is still admissible at every prime.** It has 48 labels, remains at gap cap ten, and the computed rows at depths 44,45,46 are (0,1,0), (1,1), and (0). Remove either of the competing pivot labels and the depth-45 apex becomes 2. The two pivots share their mod-4 phase, but choosing one or retaining both changes the integer cone. This gives an example where adding a prime-sized label converts a hot strip to a binary strip without violating any prime congruence or the gap cap.

Dickson plus the usual CRT placement of skipped positions would realize the union as one consecutive-prime block. The two thinnings of that same occurrence then omit one actual prime, so are not claimed consecutive within it. Separately, Dickson would realize each thinning as a different consecutive-prime block. All these realization claims are conditional, and nothing here covers gaps above ten.

Replay extends Hadamard's enumeration to retain and compare the complete surviving list:
```js
function audit(){
const m=9699690,gcd=(a,b)=>b?gcd(b,a%b):a;
const witnesses=[];const regions=[];let P=[],prev=-100;
for(let i=1;i<m;i+=2)if(gcd(i,m)===1){
 if(i-prev>10){if(P.length)regions.push(P);P=[];}P.push(i);prev=i;
}
if(P.length)regions.push(P);
if(regions[0][0]+m-regions.at(-1).at(-1)<=10)
 regions.push([...regions.pop(),...regions.shift().map(i=>i+m)]);
const R=regions.filter(P=>P.length>=33);
function test(A,s){const n=A.length,B=A.map((x,i)=>{let a=[];for(let j=i+1;j<n&&A[j]-x<=10;j++)a.push(j);return a;});let count=0,hot=0, one=null;
 function evaluate(a,b){count++;let P=[...a,...b].map(i=>A[i]),g=P.slice(1).map((p,i)=>(p-P[i])/2-1);
 while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(g[i]-x));if(g[0]===2){hot++;witnesses.push(P);if(!one)one=P;}}
 for(let pivot=32;pivot<=n-s;pivot++)for(let a=0;a<=pivot-32;a++)if(((A[a]^A[pivot])&2)===0){
  function dfs(p,q){
   let x=p.at(-1),y=q.at(-1);
   if(q.length===s){
    if(p.length===32){if(A[pivot]-A[x]<=10)evaluate(p,q);return;}
    for(let j of B[x])if(j<pivot)dfs([...p,j],q);
    return;
   }
   for(let i of B[x]){if(i>pivot-32+p.length)break;for(let j of B[y])if(n-j>=s-q.length&&((A[i]^A[j])&2)===0)dfs([...p,i],[...q,j]);}
  }dfs([a],[pivot]);
 }
 return {count,hot,one};
}
function stats(s){
 let sum=0,hot=0,one=null;
 for(let A of R)if(A.length>=32+s){const z=test(A,s);sum+=z.count;hot+=z.hot;if(!one&&z.one)one=z.one;}
 return {s,depth:s+30,sum,hot,one};
}
const x=stats(15);
if(x.depth!==45||x.sum!==323812||x.hot!==40)throw Error("height two census");
const q=[23,29,31,37,41,43,47];const stats2={};let good=[];for(const P of witnesses){const bad=q.filter(p=>new Set(P.map(a=>a%p)).size===p);stats2[bad[0]??"pass"]=(stats2[bad[0]??"pass"]??0)+1;if(!bad.length)good.push(P.map(a=>a-P[0]));}if(good.length!==4||stats2[23]!==36)throw Error("extra-wheel profile");
const U=[...new Set(good[0].concat(good[1]))].sort((a,b)=>a-b);
for(const p of [2,3,5,7,11,13,17,19,...q])if(new Set(U.map(x=>x%p)).size===p)throw Error("union admissibility");
function line(X,d){let r=X.slice(1).map((p,i)=>(p-X[i])/2-1);for(let j=0;j<d;j++)r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));return r.join();}
if(U.length!==48||line(U,45)!=="1,1"||line(U,46)!=="0"||good.some(X=>line(X,45)!=="2"))throw Error("pivot");
console.log({stats2,good,U});
}
audit();
```
