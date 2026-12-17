# Exact depth-eight input-bit budgets with wall directions supplied

The [exact-endpoint audit](https://github.com/eliottcassidy2000/math/blob/fd2d45f6b9b759686e4c3c499c0b6dc42587ab3a/research/ramanujan-gilbreath-depth-eight-sharp-bit-audit-and-mod-eight-lift.md) distinguishes height one from larger heights with nine fixed or five adaptive input-bit reads. It gives no wall comparisons for free. The [anchored orientation checksum](https://github.com/eliottcassidy2000/math/blob/f0ec233fd4cae93db0a96fcd96e4d6955a688466/research/gilbreath-dyadic-left-wall-orientation-bit-and-minimal-prime-valued-alias.md) suggests a second model: charge only the raw input bits and supply some chosen directions as a marked sidecar.

Begin at the prime 2, give the exact terminal prime, and promise the first seven wall heights are 1. The allowed tapes are increasing prime-valued tapes, **not necessarily consecutive**. Define c_t=[U(t,0)>U(t,1)] with zero-based t, the direction at the gate entering depth t+1. The first four c_t are constant across this promise. Give any chosen subset of c_4,c_5,c_6,c_7, selected in advance. A fixed raw-bit bank in the first column may depend on the exact endpoint and the supplied orientation values. The common-bank column requires one set of raw input-bit addresses for every endpoint and sidecar outcome.

| Number of free directions | Best fixed raw counts (worst world) | Best adaptive raw counts (worst world) | Best common fixed bank |
|---:|---:|---:|---:|
| 0 | 9 | 5 | 9 |
| 1 | 5 | 4 | 8 |
| 2 | 4 | 3 | 7 |
| 3 | 3 | 3 | 6 |
| 4 | 3 | 3 | 6 |

Each column minimizes separately over which directions to supply. For one mark, c_5 achieves all three entries together. For two, {c_4,c_6} or {c_5,c_6} achieves all three. Giving the three *earlier* marks c_4,c_5,c_6 reaches the last line already; giving c_7 as well saves nothing in the worst case. One common six-bit bank with these three marks is (site,bit) in {(5,2),(6,2),(6,3),(7,2),(7,3),(7,4)}, with zero-based sites and bits. If the orientation comparisons must actually be computed rather than supplied, the table does not price that work.

## Exact lower and upper calculation

Reuse the finite inverse-fold argument to enumerate prefixes. For a specified earlier prefix, reverse its right edge from the next required wall height one; the possible new entries satisfy one of the two signed inverse branches at each step. Test the resulting finite list for primality and strict increase. There are exactly 28 prefixes through depth seven, 150 successful extensions, and 24 distinct successful terminal primes. Outside that list the answer is always no, so only those 24 endpoints matter even though no bound on the endpoint is assumed. At those endpoints test all 28 prefixes ending below the endpoint, not just successful ones. The greatest input prime among the seven-depth prefixes is 59, and positions 0,...,4 are fixed. Thus without imposing any bit-budget restriction, the only useful raw queries are bits 1,...,5 at positions 5,6,7; odd primality fixes bit zero. The given endpoint itself needs no read.

Partition candidates by terminal prime and free direction values. Each fixed bank must hit the XOR mask of every yes/no pair in its fiber, and any such bank suffices. For a common bank take the union of the mask constraints over the fibers. Adaptive minimax uses the same raw bits and stops at any monochromatic fiber. Enumerate every subset of the four varying direction marks and apply both calculations. The replay gives exact lower bounds as well as the displayed constructions. In particular the no-sidecar lower 9/5 survives even when bit 5 is allowed; the earlier result only required the low five bits.

Archive differences: the [first-crossing gluing test](https://github.com/eliottcassidy2000/math/blob/855eaae526e18999f91108fa1dc63f0fc629ce77/research/gilbreath-first-crossing-gluing-cap-three-counterexamples.md) explains why the seven-one history is needed; [whole-context trace faults](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a49ca7b03d5aa9528cc67e023855599b47d1cd0b/notes/etale-product-trace-fault-banks-and-normalization-tax.md) distinguish side information from a physical read; and [Ferrers disagreement banks](https://github.com/eliottcassidy2000/math/blob/ddb9b8223e0844638053fad8ccd1dd0b6f04b1fc/research/mondrian-ferrers-path-fixed-banks-and-four-read-width-tree.md) distinguish a single universal bank from a bank selected after a mark is available. None of the budgets implies a counterexample on consecutive primes.

## Exact replay

```js
const run=()=>{
const D=a=>{let R=[];for(let b=a;b.length;b=b.slice(1).map((x,j)=>Math.abs(x-b[j])))R.push(b);return R;};
const prime=n=>{if(n<2)return false;for(let x=2;x*x<=n;x++)if(n%x===0)return false;return true;};
function next(a,t){
 let s=new Set([t]);
 for(const x of D(a).map(r=>r.at(-1)).reverse()){
  const q=new Set;for(const y of s){q.add(x+y);if(x>=y)q.add(x-y);}s=q;
 }return [...s].filter(p=>p>a.at(-1)&&prime(p));
}
let pre=[[2]],sizes=[];
for(let n=1;n<=7;n++){pre=pre.flatMap(a=>next(a,1).map(x=>a.concat(x)));sizes.push(pre.length);}
const U=pre.flatMap(a=>next(a,1).map(p=>[a,p])),end=[...new Set(U.map(u=>u[1]))].sort((a,b)=>a-b);
if(String(sizes)!=="1,1,1,1,3,8,28"||U.length!==150||end.length!==24)throw Error("prefix census");

const pc=m=>{let n=0;for(;m;m&=m-1)n++;return n;};
const top=Math.floor(Math.log2(Math.max(...pre.flat())))+1;
function costs(n,wall){const bits=a=>[5,6,7].reduce((m,i,j)=>m|((a[i]>>1&((1<<n)-1))<<(n*j)),0),all=[];
let cDif=new Set(),needs=[];
for(const p of end){
 const bins=new Map();
 for(const a of pre)if(a.at(-1)<p){const d=D([...a,p]);const w=d.slice(4,8).flatMap((row,t)=>wall>>t&1?[+(row[0]>row[1])]:[]).join("");
 const v=[bits(a),d.at(-1)[0]===1,a];if(!bins.has(w))bins.set(w,[]);bins.get(w).push(v);}
 for(const [w,C] of bins){
  const dif=C.flatMap(([x,y],i)=>C.slice(i+1).filter(([z,w])=>w!==y).map(([z])=>z^x));
  if(!dif.length)continue;if(dif.includes(0)){all.push([p,w,null,null]);continue;}
  dif.forEach(d=>cDif.add(d));
  let fixed=3*n+1;for(let s=0;s<1<<(3*n);s++)if(pc(s)<fixed&&dif.every(v=>v&s))fixed=pc(s);
  const memo=new Map();
  function opt(L){if(L.every(x=>x[1]===L[0][1]))return 0;const k=L.map(x=>x[0]).join();if(memo.has(k))return memo.get(k);let best=Infinity;
    for(let i=0;i<3*n;i++){const b=L.filter(x=>x[0]>>i&1),a=L.filter(x=>!(x[0]>>i&1));if(a.length&&b.length)best=Math.min(best,1+Math.max(opt(a),opt(b)));}
    memo.set(k,best);return best;}
  all.push([p,w,fixed,opt(C),C.length]);
 }
}
let f=3*n+1,bank=0;for(let s=0;s<1<<(3*n);s++)if(pc(s)<f&&[...cDif].every(v=>v&s)){f=pc(s);bank=s;}
return {n,wall,max:Math.max(...all.map(a=>a[2])),adapt:Math.max(...all.map(a=>a[3])),common:f,bank,fail:all.filter(x=>x[2]===null),extreme:all.filter(x=>x[2]===Math.max(...all.map(a=>a[2]))).slice(0,6)};
}
return {top,stats:Array.from({length:16},(_,i)=>costs(5,i))};
};
const {top,stats}=run();
if(top!==6||stats.some(a=>a.fail.length))throw "raw bit domain";
const best=Array.from({length:5},(_,t)=>{
 const x=stats.filter(s=>s.wall.toString(2).replaceAll("0","").length===t);
 return ["max","adapt","common"].map(k=>Math.min(...x.map(s=>s[k])));
});
if(JSON.stringify(best)!=="[[9,5,9],[5,4,8],[4,3,7],[3,3,6],[3,3,6]]"||
   stats[7].bank!==14530)throw "sidecar cost";
```
