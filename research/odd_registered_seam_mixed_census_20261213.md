# Closing the explicit odd mixed-seam census through width 73

[Erdős's apex reduction](https://github.com/eliottcassidy2000/math/commit/57789216dc92f92e0e78541cbc45ebcb6261d353) solves the mixed case for sufficiently large widths but does not specify its threshold. [Gauss's positive census](https://github.com/eliottcassidy2000/math/commit/7fd4549a54b8abc70ef232f6d52e5662d70bbb9d) reaches 43. The remaining mixed cycle types are now certified at **45, 47, 49, 51, 53, 55, 57, 59, 61, 63, 65, 67, 69, 71 and 73**. The exact minimum throughout this range is k at n=2k+1 if at least k labels move, and k+1 otherwise. The finite gap above 73 is not exhausted.

## A smaller census, with all exclusions accounted for

Let m be the total moved, b the number of cycles of length at least three, and c the number of transpositions. The edge bound handles m<k. The proven [zigzag bound](https://github.com/eliottcassidy2000/math/commit/3e53d2a6b8a08939729de9c34d5d3c7f5505be66) applies when b=0 or m−b≥k. The [rainbow-crown bound](https://github.com/eliottcassidy2000/math/commit/7c4eb8bea7da84e0e77fa4a4bacb9b0d11913948) applies when c=0 or m−2c≥k−1 (at least k−1 long-cycle edges and one available transposition if needed). For every leftover pattern, c≥1 and b≤(m−2)/3. Thus m−b≤k−1 implies m≤floor((3k−5)/2). Only partitions of this short strip into parts ≥2 need enumerating; all remaining labels are fixed.

| Width | Previously unresolved cycle types | Verified |
|---:|---:|---:|
| 45 | 368 | 368 |
| 47 | 484 | 484 |
| 49 | 619 | 619 |
| 51 | 799 | 799 |
| 53 | 1,020 | 1,020 |
| 55 | 1,301 | 1,301 |
| 57 | 1,638 | 1,638 |
| 59 | 2,076 | 2,076 |
| 61 | 2,597 | 2,597 |
| 63 | 3,253 | 3,253 |
| 65 | 4,048 | 4,048 |
| 67 | 5,033 | 5,033 |
| 69 | 6,214 | 6,214 |
| 71 | 7,682 | 7,682 |
| 73 | 9,428 | 9,428 |

For each type the replay proposes a simultaneous labeling and checks all k displacement pairs. A pair of shifts at unit difference gives one Hamilton cycle of the crown. Every certified pair has a shift of an omitted comparison, so cutting each cycle yields a spanning path. Additional omissions merely break paths into shorter paths. For widths 61 and up the proposer uses pair swaps, occasional uphill reversals, and periodic deterministic restarts. The seeded proposals are not evidence by themselves, and no negative search is used: the replay checks the labeling, the exact cover of the displacement set, all unit differences, and a literal omitted comparison in every pair.

## Archive ledger

- [March Burnside/GF(2) factorization](https://github.com/eliottcassidy2000/math/blob/472c8c3500e22d270cdd5326232406c0987f4a78/05-knowledge/results/burnside_gf2_bridge_s263.out): classify by cycle type before enumerating labeled objects. The fixed-orientation and cut-space formulas do not certify any path layer here.
- [July flip-rank balanced-cut test](https://github.com/eliottcassidy2000/math/blob/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0/05-knowledge/hypotheses/HYP-3803-flip-rank-balanced-cut-shape-n6-transition.md): the failure of a particular cut template does not rule out alternate support geometries. Here a verified unit-pairing labeling is a sufficient witness, not a necessary characterization of layerability.
- [July two-slot moment dichotomy](https://github.com/eliottcassidy2000/math/blob/867d5ece7a20dc68a15722d2c77bda5fdbc9bf1c/01-canon/theorems/THM-3022-two-slot-moment-dichotomy-for-weight-sequences.md): exact finite residual tests should be kept separate from the analytic branches that already close. No moment determinant is asserted to give the path decomposition.

```js
function* parts(n,min=2){if(!n){yield [];return;}for(let v=min;v<=n;v++)for(const t of parts(n-v,v))yield [v,...t];}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function run(n){
 const k=n>>1,phi=Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1).length;
 const adj=Array.from({length:n},(_,d)=>Array.from({length:n-1},(_,i)=>i+1).filter(e=>gcd(Math.abs(d-e),n)===1));
 let seed=0x1e1f00d,total=0,tries=0,worst=0,worstType=[],hash=0;
 const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
 const f=new Int32Array(n),from=new Int32Array(n),to=new Int32Array(n),seenHit=new Uint32Array(n);
 for(let m=k;m<=Math.min(n,Math.floor((3*k-5)/2));m++)for(const type of parts(m)){
   const b=type.filter(l=>l>=3).length,c=type.length-b;
   if(!b||!c||m-b>=k||m-2*c>=k-1)continue;
   total++;
   let offset=0,q=0;
   for(const l of type){for(let j=0;j<l;j++){from[q]=offset+j;to[q++]=offset+(j+1)%l;}offset+=l;}
   for(let i=0;i<n;i++)f[i]=i;
   let hit=[],t=0;
   for(t=1;t<=200000;t++){
     for(let j=0;j<m;j++){let d=f[to[j]]-f[from[j]];if(d<0)d+=n;if(seenHit[d]!==t){seenHit[d]=t;hit.push(d);}}
     if(hit.length>=k){
       const P=new Set(hit.slice(0,k)),R=new Int32Array(n).fill(-1),seen=new Uint32Array(n);
       function go(d,token){for(const e of adj[d])if(!P.has(e)&&seen[e]!==token){seen[e]=token;if(R[e]===-1||go(R[e],token)){R[e]=d;return true;}}return false;}
       if([...P].every((d,i)=>go(d,i+1))){
         const actual=new Set(Array.from({length:m},(_,i)=>(f[to[i]]-f[from[i]]+n)%n)),cover=new Set();
         if(new Set(f).size!==n)throw Error("not a permutation");
         for(let e=1;e<n;e++)if(R[e]>=0){
           const d=R[e];
           if(cover.has(e)||cover.has(d)||gcd(Math.abs(d-e),n)!==1||!actual.has(d))throw Error("invalid certificate");
           cover.add(e);cover.add(d);hash=(Math.imul(hash,31)+d*n+e)>>>0;
         }
         if(cover.size!==n-1)throw Error("not a decomposition");
         break;
       }
     }
     hit=[];for(let j=n-1;j>0;j--){const i=rand()%(j+1),z=f[i];f[i]=f[j];f[j]=z;}
   }
   seenHit.fill(0);
   if(t>200000)throw Error("no witness "+n+" "+type);
   tries+=t;if(t>worst){worst=t;worstType=type;}
 }
 return {n,phi,total,tries,worst,worstType,hash};
}
const want=[[45,368,3871310664],[47,484,1549503228],[49,619,3234778028],[51,799,2424241549],[53,1020,3297547262],[55,1301,3660325913],[57,1638,3185848996],[59,2076,1476481044]];
for(const [n,total,hash] of want){const x=run(n);if(x.total!==total||x.hash!==hash)throw Error("unexpected census");console.log(x);}

const runHill=(()=>{
function* parts(n,min=2){if(!n){yield [];return;}for(let v=min;v<=n;v++)for(const t of parts(n-v,v))yield [v,...t];}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function run(n){
 const k=n>>1,phi=Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1).length;
 const adj=Array.from({length:n},(_,d)=>Array.from({length:n-1},(_,i)=>i+1).filter(e=>gcd(Math.abs(d-e),n)===1));
 let seed=0x1e1f00d,total=0,tries=0,worst=0,worstType=[],hash=0;
 const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
 const f=new Int32Array(n),from=new Int32Array(n),to=new Int32Array(n),seenHit=new Uint32Array(n);
 for(let m=k;m<=Math.min(n,Math.floor((3*k-5)/2));m++)for(const type of parts(m)){
   const b=type.filter(l=>l>=3).length,c=type.length-b;
   if(!b||!c||m-b>=k||m-2*c>=k-1)continue;
   total++;
   let offset=0,q=0;
   for(const l of type){for(let j=0;j<l;j++){from[q]=offset+j;to[q++]=offset+(j+1)%l;}offset+=l;}
   for(let i=0;i<n;i++)f[i]=i;
   let hit=[],t=0,best=-1,i0=-1,i1=-1;
   for(t=1;t<=200000;t++){
     for(let j=0;j<m;j++){let d=f[to[j]]-f[from[j]];if(d<0)d+=n;if(seenHit[d]!==t){seenHit[d]=t;hit.push(d);}}
     if(hit.length>=k){
       const P=new Set(hit.slice(0,k)),R=new Int32Array(n).fill(-1),seen=new Uint32Array(n);
       function go(d,token){for(const e of adj[d])if(!P.has(e)&&seen[e]!==token){seen[e]=token;if(R[e]===-1||go(R[e],token)){R[e]=d;return true;}}return false;}
       if([...P].every((d,i)=>go(d,i+1))){
         const actual=new Set(Array.from({length:m},(_,i)=>(f[to[i]]-f[from[i]]+n)%n)),cover=new Set();
         if(new Set(f).size!==n)throw Error("not a permutation");
         for(let e=1;e<n;e++)if(R[e]>=0){
           const d=R[e];
           if(cover.has(e)||cover.has(d)||gcd(Math.abs(d-e),n)!==1||!actual.has(d))throw Error("invalid certificate");
           cover.add(e);cover.add(d);hash=(Math.imul(hash,31)+d*n+e)>>>0;
         }
         if(cover.size!==n-1)throw Error("not a decomposition");
         break;
       }
     }
     if(t%512===0){for(let j=n-1;j>0;j--){const i=rand()%(j+1),z=f[i];f[i]=f[j];f[j]=z;}best=-1;}else{if(best>hit.length&&i0>=0&&(rand()&31)!==0){const z=f[i0];f[i0]=f[i1];f[i1]=z;}else best=hit.length;i0=rand()%n;i1=rand()%n;const z=f[i0];f[i0]=f[i1];f[i1]=z;}hit=[];
   }
   seenHit.fill(0);
   if(t>200000)throw Error("no witness "+n+" "+type);
   tries+=t;if(t>worst){worst=t;worstType=type;}
 }
 return {n,phi,total,tries,worst,worstType,hash};
}
return run;})();
for(const [n,total,hash] of [[61,2597,3811028708],[63,3253,4092908825],[65,4048,2579997456],[67,5033,1984959879],[69,6214,494610758],[71,7682,2910440656],[73,9428,2391929690]]){const x=runHill(n);if(x.total!==total||x.hash!==hash)throw Error("unexpected hill census");console.log(x);}
```
