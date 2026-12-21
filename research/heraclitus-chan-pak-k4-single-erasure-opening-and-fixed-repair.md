# One marked erasure in the nine-vertex K4 sparse bank

Start with [Euler's exact six-read tree](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md) and [Littlewood's seven-fixed lower and upper bound](https://github.com/eliottcassidy2000/math/blob/4becf5bf430f2ba14d88a871d007afa57d92ee12/research/littlewood-chan-pak-k4-fixed-seven-adaptive-six.md). Keep all 193 legal physical border masks, the same 64 labeled cores and the same Hamilton bit. An erasure is marked, costs one report, and a physical mask may not be reused on the same branch. A different mask with the same truth table is a different physical probe.

**Seven adaptive reports are necessary and sufficient with one erasure. Every one of the 65 balanced physical masks can open an optimal tree** (62 classes up to complement). No unbalanced first mask can open such a tree. Fixed banks need at least eight reports; the specific seven-mask bank in Littlewood's note requires exactly four added masks to withstand one erasure. Thus the unrestricted fixed optimum lies in [8,11]; we do not claim the lower endpoint is sharp.

## Why the budgets differ

A first erasure leaves 64 cores; six subsequent binary reports are necessary. In a depth-seven tree, on a successful first read each answer leaves a branch with six attempts and one still-available erasure. Force that next report to be erased; only five bits remain, so each initial fiber has size at most 32. Both must be 32. The same capacity bound on every node supplies the admissible split cutoff in the search below.

A seven-probe fixed bank tolerating one erasure would still identify the core after deleting any specified mask, contradicting Littlewood's exhaustive six-fixed result. For the *named* seven-probe bank, the 104 core pairs at distance one are exactly the pairs that need another separating mask. The appended masks [1152,2056,1027,1026] cover them all. No three fresh masks cover them: an exact set cover branches on all masks hitting a chosen still-uncovered pair, deleting the covered pairs. No budget is lost by not storing which masks were used: a mask previously used hits none of the remaining pairs.

## Replay

Paste the first block after Euler's replay (it supplies A and read). It checks each of the 64 inputs at each of seven possible erasure positions and with no erasure. The root-specific search certifies an optimal strategy for every balanced opening separately.

```js

const full=(1n<<64n)-1n;
const wt=x=>{let a=0;for(;x;x&=x-1n)a++;return a};
const probes=[...A].filter(([q,b])=>b&&b!==full), bad=new Set;
function solve(S,l,e,used){
 if(wt(S)<=1)return 1;
 if(wt(S)>(1<<(l-e)))return 0;
 const id=[S,l,e,used.slice().sort((a,b)=>a-b)].join(':');
 if(bad.has(id))return 0;
 const k=1<<(l-e-1), b=S.toString(16);
 const choices=probes.filter(([q,t])=>!used.includes(q)&&wt(S&t)>0&&wt(S&~t)>0&&wt(S&t)<=k&&wt(S&~t)<=k);
 choices.sort(([q,x],[r,y])=>Math.abs(wt(S&x)*2-wt(S))-Math.abs(wt(S&y)*2-wt(S)));
 for(const [q,t] of choices){
   const v=[...used,q], a=solve(S&~t,l-1,e,v);if(!a)continue;
   const b=solve(S&t,l-1,e,v);if(!b)continue;
   const c=e?solve(S,l-1,0,v):1;if(!c)continue;
   return [q,a,b,c];
 }
 bad.add(id);return 0;
}
const tree=solve(full,7,1,[]);
let samples=0, max=0;
for(let x=0;x<64;x++)for(let er=0;er<=7;er++){
 let z=tree, d=0, s=full, used=new Set;
 while(Array.isArray(z)){
  const [q,a,b,c]=z;if(used.has(q))throw Error("repeat");used.add(q);
  const t=A.get(q);if(d===er)z=c;else if(read(q,x)){s&=t;z=b;}else{s&=~t;z=a;}
  d++;if(d>7)throw Error("depth");
 }
 if(z!==1||s!==1n<<BigInt(x))throw Error("decode");samples++;max=Math.max(max,d);
}
console.log({root:tree[0],failedStates:bad.size,samples,max});

const opening=[];
for(const [q,t] of probes)if(wt(t)===32){
  const u=[q];
  if(solve(t,6,1,u)&&solve(full^t,6,1,u)&&solve(full,6,0,u))opening.push(q);
}
if(opening.join()!=="128,192,1024,2056,2112,2120,2240,3072,3144,3208,3272,16,24,2072,3152,3160,768,264,776,280,384,904,912,920,2049,2113,3137,3201,3265,2,3,2051,3138,3139,257,769,259,897,898,899,2057,3081,3089,3097,3082,3083,544,33,545,35,48,561,562,563,265,393,401,409,394,395,96,97,113,114,115" || probes.filter(([q,b])=>wt(b)===32).length!==65 || samples!==512 || max!==7)throw Error("opening census");
```

The following independent block goes after Euler's replay too. It verifies the named fixed retrofit and exhausts all smaller retrofits, not arbitrary eight-, nine- or ten-mask fixed banks.

```js

const fixed=[3082,920,3144,2058,3083,280,531], pairs=[];
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){
 const d=fixed.filter(q=>read(q,i)!==read(q,j)).length;
 if(d===0)throw Error("base not injective");if(d===1)pairs.push([i,j]);
}
const goal=(1n<<BigInt(pairs.length))-1n;
const p=[...A.keys()].filter(q=>!fixed.includes(q)).map(q=>[q,pairs.reduce((c,[i,j],k)=>c|(read(q,i)!==read(q,j)?1n<<BigInt(k):0n),0n)]);
const by=pairs.map((_,i)=>p.filter(([q,s])=>s>>BigInt(i)&1n));
let calls=0;const memo=new Set();
function solve(rem, budget) {
 calls++;if(!rem)return [];if(!budget)return null;
 const key=rem+":"+budget;if(memo.has(key))return null;
 let cand=null;for(let i=0;i<pairs.length;i++)if(rem>>BigInt(i)&1n&&(!cand||by[i].length<cand.length))cand=by[i];
 for(const [q,b] of cand){
  const later=solve(rem&~b,budget-1);
  if(later)return [q,...later];
 }
 memo.add(key);return null;
}
let bnk=null,counts=[];
for(let k=1;k<=9;k++){calls=0;bnk=solve(goal,k);counts.push(calls);if(bnk)break;}
if(new Set(fixed.concat(bnk)).size!==fixed.length+bnk.length)throw Error("duplicate");
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if(fixed.concat(bnk).filter(q=>read(q,i)!==read(q,j)).length<2)throw Error("bad");
if(pairs.length!==104||counts.join()!=="63,4060,257080,21602"||bnk.join()!=="1152,2056,1027,1026")throw Error("fixed cover");
console.log({bnk,counts});

```

## Transfer boundary

This is a resource gap on a single tournament output bit. A marked erasure can force another measurement even though it carries no information about the unknown core. It is neither the Tate manuscript's ordinary matrix-rank perturbation nor an unresolved Hamilton-count existence result. The old six-bit summary just counts core labels; it cannot by itself certify that any physically allowed bank remains injective when a particular read is missing.

**Later cross-check.** [Littlewood's different opening](https://github.com/eliottcassidy2000/math/blob/3130ddd859c2b73b330be73da55eb360cca213d3/research/littlewood-chan-pak-k4-fixed-erasure-ten.md) gives a ten-mask fixed bank, hence the live unrestricted bracket is now [8,10]. This does not lower the four additions needed by the original named bank. [Cauchy independently extends the adaptive budget through nine erasures](https://github.com/eliottcassidy2000/math/blob/481d8f95a3d698a15348c1eccd3f52debb21282a/research/cauchy-chan-pak-k4-sparse-adaptive-erasure-budget.md); the all-balanced-opening classification here concerns one erasure.
