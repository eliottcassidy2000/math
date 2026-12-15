# Eight adaptive seam reads reconstruct the full five-label board

The [eight-read modulo-four lower bound](https://github.com/eliottcassidy2000/math/commit/3df54d02cf492a061cbb341c8336042c172dfa54) identifies a full modulo-four report, but its upper bound need not leave time for the final exact read. This replay builds a **joint** tree: at most eight reads total, including the adaptive exact read on a cut/converse pair. The protocol only asks exact sums after determining that the full modulo-four report is an ambiguous pair. Under that protocol eight is optimal by the existing lower bound on reaching the full report. This does not price arbitrary interleaving of exact sums with residue queries.

Use all fifteen four-arc seam functions on the ten labeled comparison bits, and make one candidate for each distinct modulo-four report. Mark the sixteen candidates with two boards behind them. For a subset A of reports and b remaining reads, accept a singleton unmarked report immediately. Accept a singleton marked report only if b≥1. For all larger sets, try a seam for which all nonempty answer branches are solvable with b−1. Every available modulo-four query has exactly this form; this is exact, not a heuristic. In the replay the search orders candidates by largest child and uses 4^b as a safe capacity bound. Unused seam labels never need to be tracked: once an answer is constant on the live set, querying it again cannot help. The first seam is free to choose by label symmetry, though the existence of the exhibited tree needs only one choice. At a marked leaf, read any seam whose exact sums differ on its two listed boards; the replay checks this for every pair.

The tree finishes at total depth 5 on 415 distinct reports, depth 6 on 322, depth 7 on 229, and depth 8 on 42. Counts are over the **1,008 reports**, not over 1,024 labeled boards. It is intentionally not optimized for the mean. No adaptive exact read is needed on a singleton board.

This combines the earlier [nine fixed reads](https://github.com/eliottcassidy2000/math/commit/a9100f0675aa7b7742fcbe5b1ba5ee3334df788f), [adaptive modulo-four stage](https://github.com/eliottcassidy2000/math/commit/3df54d02cf492a061cbb341c8336042c172dfa54), and [planned exact upgrades](https://github.com/eliottcassidy2000/abstract-structures/commit/7c39afacc242b986dd6aebc11b9e9b7417a2acf1) without adding their separate worst cases. The marked leaves carry their own one-step budget from the beginning.

```js
const result = (() => {
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const V=[0,1,2,3,4],E=[];for(const j of V)for(let i=0;i<j;i++)E.push([i,j]);
const edge=(a,b)=>E.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
const S=[];
for(const i of V){const u=V.filter(x=>x!==i);for(const j of [1,2,3]){
 const a=[u[0],u[j]],b=u.filter(x=>!a.includes(x));
 S.push({a,b,mask:a.flatMap(x=>b.map(y=>1<<edge(x,y))).reduce((x,y)=>x|y,0)});
}}
const F=Array.from({length:1024},(_,x)=>S.map(({mask})=>pc(x&mask)&3));

const exact=(x,j)=>pc(x&S[j].mask);
const representatives=new Map();for(let x=0;x<F.length;x++){
 const k=F[x].join('');if(!representatives.has(k))representatives.set(k,[]);representatives.get(k).push(x);
}
for(const g of representatives.values())if(g.length>1){
 if(g.length!==2||!S.some((_,j)=>exact(g[0],j)!==exact(g[1],j)))throw Error('unresolved exact terminal pair');
}
const R=[...new Map(F.map(r=>[r.join(''),r])).values()];const freq=new Map();for(const row of F)freq.set(row.join(''),(freq.get(row.join(''))??0)+1);const doubled=R.reduce((m,r,i)=>(freq.get(r.join(''))>1)?m|(1n<<BigInt(i)):m,0n);
const masks=S.map((_,j)=>Array.from({length:4},(_,a)=>R.reduce((m,x,i)=>x[j]===a?m|(1n<<BigInt(i)):m,0n)));
const T=Uint8Array.from({length:65536},(_,i)=>pc(i)), mb=new Map();
function count(x){if(mb.has(x))return mb.get(x);let n=0;for(let y=x;y;y>>=16n)n+=T[Number(y&65535n)];mb.set(x,n);return n;}
const all=(1n<<BigInt(R.length))-1n, fail=new Map(), win=new Map(), choice=new Map();let checked=0;
function go(A,b){
 const n=count(A);if(n<=1)return !(A&doubled)||b>=1;if(b===0||n>4**b)return false;
 if((fail.get(A)??-1)>=b)return false;if((win.get(A)??99)<=b)return true;
 checked++;const opts=[];
 for(let j=0;j<(A===all?1:15);j++){
 const C=masks[j].map(x=>x&A).filter(Boolean);if(C.length<=1)continue;C.sort((x,y)=>count(y)-count(x));
 if(count(C[0])<=4**(b-1))opts.push([j,C]);}
 opts.sort((a,b)=>count(a[1][0])-count(b[1][0]));
 for(const [j,C] of opts)if(C.every(x=>go(x,b-1))){win.set(A,b);choice.set(A,j);return true;}
 fail.set(A,b);return false;
}
const res=[];for(let b=8;b<=9;b++){const start=checked;const w=go(all,b);res.push([b,w,checked-start]);if(w)break;}
function dist(A,k,out){if(count(A)===1){k+=+(!!(A&doubled));out[k]=(out[k]??0)+1;return;}const j=choice.get(A);if(j===undefined)throw Error('missing');for(let x of masks[j])if(x&A)dist(x&A,k+1,out);}
const hist={};dist(all,0,hist);
return {N:R.length,res,hist,root:choice.get(all),cache:[mb.size,fail.size]};
})();
if(result.N!==1008||result.res[0][0]!==8||!result.res[0][1]||JSON.stringify(result.hist)!=='{"5":415,"6":322,"7":229,"8":42}')throw Error(JSON.stringify(result));
console.log(result);
```
