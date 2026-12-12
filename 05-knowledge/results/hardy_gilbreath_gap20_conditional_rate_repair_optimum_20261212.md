# The conditional leading-rate optimum for two gap-20 repairs
December 12, 2026 · Hardy

Keep all 31 peak boards of the marked gap-20 model. Require binary entry by depth 17 for every re-maximized retained completion. A unit action is either a required site or one fixed start residue at an odd prime that enforces a missing class. The [guard–mark frontier](https://github.com/eliottcassidy2000/math/commit/37ba42a25949dd9f6b873bf90ccb00dcccc028d4) shows the minimum cost is two. Optimize the leading asymptotic rate for prime realizations of these retained maximal patterns, **conditional on Hardy–Littlewood in the indicated arithmetic progressions**.

There are exactly two maximizing instructions, and they describe the same 204 boards and the same allowed starts:

- At 47 omit half-offset residue 6, and at 59 omit half-offset residue 1. These fix the start at −12 mod 47 and −2 mod 59 in ordinary prime coordinates.
- At 59 omit half-offset residue 1, and require half-offset 320 to be present.

This [equivalence was observed by Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797072865684339). The new point is completeness across all minimum-cost instructions, including every actual guard prime, rather than just comparison with the family-count winner. The best alternative instructions have 0.670450272… of the optimum's leading coefficient. The 332-board family-count winner (forbid 414 and require 599) can reach only 0.340900545… of the optimum. Both comparisons are at exponent 194; families with shortest size 196 lose two powers of log X. These are conditional rates for this finite family, not a claim of any prime occurrence.

## Exact comparison

For each compatible guard, consider the class it excludes inside the 208-site envelope. It may only exclude sites omitted by every peak, namely 288,414,617. A guard excluding none is irrelevant to a minimal two-action repair: one nonneutral action alone cannot achieve the cutoff. At most two odd primes larger than the span need be retained as candidates, the smallest two 739 and 743. All larger primes have the same possible singleton deletions, and for an n-site board the loss for fixing a particular allowed residue there is a factor 1/(p−n). Replacing a larger prime by a smaller unused one above the span strictly improves this rate without changing which sites the guard excludes.

For each union of excluded classes, re-maximize by taking the inclusion-minimal unions of this mask with the original maximal omission masks. Then require the present marks. This can be checked by hitting the omission set of every remaining board with depth greater than 17, using only sites present in all peaks. Enumerate all such repairs, not only those maximizing the number of surviving boards. This leaves 400 finite candidate instructions after the prime domination rule. 320 have shortest length 194 and 80 have shortest length 196. At length 194 there are four board-level repair families, with 80 arithmetic variants each: omit all three universal omissions, or omit 414 and require one of 320,555,599.

For a shortest-size survivor S with n sites, write ν_p(S) for the number of ordinary offset classes represented by its sites. The normalized finite coefficient is the integer

    ∏_{p≤743, p not a specified guard} (p−ν_p(S)).

Every factor p that has one fixed allowed start class contributes 1 here instead of p−ν_p(S). After fixing the size n the remaining normalization and the prime tail are common, so the comparison is exact by summing these integer weights only over shortest-size boards. Realizations of different maximal boards under one repair are disjoint for starts larger than the span: otherwise the union would itself give an admissible extension under the same repair, contrary to maximality. The same maximality would force each such realization to be consecutive within its span. This still uses the prime-tuple conjecture for the stated asymptotic, not for the finite coefficient optimization.

## Replay

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const sort=s=>s.sort((a,b)=>a-b),Q=[],left=[263,275],right=[[540,560],[540,564],[542,560]];
for(let p=2;p<=737;p++)if(Q.every(q=>p%q))Q.push(p);
const B=left.flatMap(x=>right.map(y=>sort([...core,x,...y])));
const marks=[263,275,540,542,560,564],Sigs=[],maxima=[],cert=[[],[]],allMaximal=new Set();
const pools=[new Set(),new Set(),new Set(),new Set()],sizes=[];
function yes(c,msg){if(!c)throw Error(msg);}
function holes(S,p){const seen=new Set(S.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(i=>!seen.has(i));}
function row(S){const a=S.slice(1).map((v,i)=>v-S[i]);let l=a.length;for(let d=0;d<122;d++,l--)for(let i=0;i<l-1;i++)a[i]=Math.abs(a[i]-a[i+1]);return a.slice(0,l);}
const occ=S=>Q.filter(p=>p>2&&p<=S.length).every(p=>holes(S,p).length);
function pack(xs){return xs.reduce((m,x)=>m|(1n<<BigInt(x)),0n);}
function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const force=[[3,1],[5,1],[7,6],[11,9],[13,4],[17,9],[19,2],[23,6],[29,26],[31,26],[37,3],[41,37],[43,22],[53,49]];
let U,all;
for(let k=0;k<B.length;k++){
 const S=B[k];yes(S.length===124&&row(S)[0]===7&&occ(S),"boundary");
 const cuts=Q.filter(p=>p>2&&p<=125).map(p=>[p,holes(S,p)]).filter(([,H])=>H.length===1).map(([p,H])=>[p,H[0]]);
 yes(same(cuts,force),"forced classes");
 const E=Array.from({length:738},(_,x)=>x).filter(x=>cuts.every(([p,r])=>x%p!==r));
 if(k===0){U=E;all=pack(U);}else yes(same(U,E),"single-site envelope");
 const C=U.filter(x=>!S.includes(x));yes(U.length===208&&C.length===84,"universe sizes");
 const P=Q.filter(p=>p>2&&p<=208).map(p=>[p,holes(S,p).map(r=>C.filter(x=>x%p===r))]);
 yes(P.every(([,A])=>A.length),"base admissibility");
 const active=P.filter(([,A])=>A.every(r=>r.length));
 yes(same(active.map(([p])=>p),[47,59,61,71,83,89]),"active primes");
 const pairTest=active.filter(([,A])=>A.length===2);yes(pairTest.length===1&&pairTest[0][0]===47,"pair-only prime");
 const guard=active.map(([,A])=>A.map(pack)),seen=new Set();
 function go(i,m){if(i===guard.length){seen.add(m);return;}for(const x of guard[i])go(i+1,m|x);}
 go(0,0n);
 const o=[...seen].map(m=>[pop(m),m]).sort((a,b)=>a[0]-b[0]),M=[];
 for(const [n,m] of o) {
  if(!M.some(p=>(p&m)===p)){M.push(m);pools[0].add(m);}
 }
 sizes.push([o.length,M.length]);
}

let prime=Q.slice();for(let p=738;p<=743;p++)if(prime.every(x=>p%x))prime.push(p);
const old=[...pools[0]],peak=old.filter(m=>pop(m)===8),univO=peak.reduce((a,b)=>a&b,all),can=all&~peak.reduce((a,b)=>a|b,0n);
const ofs=m=>U.filter(x=>m&(1n<<BigInt(x))), cache=new Map();
function ent(m){if(cache.has(m))return cache.get(m);const s=U.filter(x=>!(m>>BigInt(x)&1n)),a=s.slice(1).map((x,i)=>x-s[i]);let n=a.length,dep=0;while(a.slice(0,n).some(x=>x>1)){for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);n--;dep++;}cache.set(m,dep);return dep;}
let guards=[];for(const p of prime.filter(q=>q!==2)){const R=Array(p).fill(0n);for(const j of U)R[j%p]|=1n<<BigInt(j);
 for(const r of new Set(ofs(univO).map(x=>x%p))){const m=R[r];if(m&&!(m&~univO))guards.push({p,r,m});}}
const families=new Map(), rep=[];
function get(A,k){
 const key=[A,k].join();if(families.has(key))return families.get(key);
 const max=[];for(const m of [...new Set(old.map(z=>z|A))].sort((a,b)=>pop(a)-pop(b)))if(!max.some(z=>(m&z)===z))max.push(m);
 const H=max.filter(z=>ent(z)>17).map(z=>z&can), M=new Set();
 function go(t,z){const h=H.find(q=>!(q&z));if(h===undefined){
   if(!t)M.add(z);else for(let v=can&~z;v;v&=v-1n)go(t-1,z|(v&-v));return;
 }if(t)for(let v=h;v;v&=v-1n)go(t-1,z|(v&-v));}go(k,0n);
 const out=[...M].map(mark=>{const s=max.filter(x=>!(x&mark)),n=208-Math.max(...s.map(pop));return {mark,n,N:s.length,ls:s.filter(x=>208-pop(x)===n)};});
 families.set(key,out);return out;
}
const weightsCache=new Map();
function weights(m){
 let q=weightsCache.get(m);if(q)return q;
 const s=U.filter(x=>!(m>>BigInt(x)&1n)),f=new Map(prime.map(p=>[p,BigInt(p-new Set(s.map(x=>p===2?0:x%p)).size)]));
 q={product:[...f.values()].reduce((a,b)=>a*b,1n),f};weightsCache.set(m,q);return q;
}
function add(A,gs,k){
 for(const h of get(A,k)){let v=0n;for(const m of h.ls){const {product,f}=weights(m);v+=product/gs.reduce((a,g)=>a*f.get(g.p),1n);}
  rep.push({A:ofs(A),gs:gs.map(g=>[g.p,g.r]),mark:ofs(h.mark),n:h.n,N:h.N,L:h.ls.length,v});
 }
}
add(0n,[],2);
for(let i=0;i<guards.length;i++){const g=guards[i];add(g.m,[g],1);
 for(let j=i+1;j<guards.length;j++){const h=guards[j];if(g.p===h.p)continue;add(g.m|h.m,[g,h],0);}
}
rep.sort((a,b)=>a.n-b.n||(a.v>b.v?-1:a.v<b.v?1:0));
const first=rep[0],rec=rep.slice(0,12).map(({v,...r})=>({...r,relative:String(v*1000000000n/first.v)}));
const selected=rep.filter(o=>o.A.join()==="414"&&o.mark.join()==="599").slice(0,3);
if(rep.length!==400||first.n!==194||rep.filter(o=>o.n===first.n&&o.v===first.v).length!==2||first.gs.map(g=>g[0]).join()!=='47,59'||rep[1].mark.join()!=='320')throw Error('rate optimum');
const optShape=rep.filter(o=>o.n===first.n).reduce((h,o)=>{const k=o.A+"|"+o.mark;h[k]=(h[k]||0)+1;return h;},{});
console.log({N:rep.length,rec,selected:selected.map(({v,...x})=>({...x,ratio:String(first.v*1000000000n/v)})),hist:rep.reduce((h,o)=>(h[o.n]=(h[o.n]||0)+1,h),{}),optShape});

```
