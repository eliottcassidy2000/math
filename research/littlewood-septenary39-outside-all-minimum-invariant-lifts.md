# A width-39 bank needs rows outside every minimum Fano-invariant lift

The forced septenary triple demand D has a positive Fano-invariant lift at denominator eight, and [eight is first](https://github.com/eliottcassidy2000/math/blob/011b66c848bde137eaf752585313537f711812c6/research/littlewood-septenary39-invariant-denominator-eight.md). There are exactly **12** Fano-invariant multisets realizing 8D, three of which use 312 distinct rows. The union of all twelve supports consists of **1,204 rows from 16 full Fano orbits**.

**No width-39 bank uses only those 1,204 rows. In fact, any such bank needs at least two rows outside the union.** This rules out rounding even the pooled carrier of all minimum-scale positive invariant solutions. It does not assume that the bank itself is invariant, and it still does not rule out width 39.

## Exhausting the minimum-scale support

There are 46 marked Fano orbits on the 5,040 permutations and 15 joint orbits on the 1,225 triple cells. A nonnegative invariant multiset is exactly a nonnegative orbit multiplicity vector; each cell equation is constant on its joint orbit. Sum the 15 exact incidence columns to 8D. At each step choose an unsatisfied cell; enumerate all allowable bounded counts of the orbits incident to it, checking every cell capacity. Once its demand is met, none of those variables can be increased in any continuation. This gives 12 solutions in 54 cell nodes. A lift is simple precisely when none of its positive orbit multiplicities exceeds one.

## Rounding checks

Use the 1,204 pooled rows, each available at most once. Solve the full 1,225-cell demand. For a cell of residual demand one or two choose the corresponding number of distinct still-available rows through that cell. Remove any row that would overshoot a filled cell; backtrack if the number of remaining rows through any cell is smaller than its residual demand. No solution appears in 1,694 nodes.

For exactly one row outside the pool, there are only 30 forced-row tests: full Fano invariance of the pool and D lets us move the exceptional row to its orbit representative. Then fill the rest from inside the pool. All fail, in 1,614 nodes in total. This is a support obstruction for actual nonnegative integral realization; it is compatible with an [unscaled signed realization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/septenary39-signed-transport-lattice-no-congruence-obstruction.md).

## Replay

```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}

const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));
const bas=perms.filter(P=>V.every(i=>((i&1?P[0]:0)^(i&2?P[1]:0)^(i&4?P[3]:0))===P[i-1]));
const GA=bas.map(P=>[V.map(i=>P.indexOf(i)+1),V.map(x=>V.find(y=>V.every(z=>dot(y,P[z-1])===dot(x,z))))]);
if(GA.length!==168)throw Error("group");
const act=(P,[gi,gt])=>gi.map(i=>gt[P[i-1]-1]);
const C=new Map(),visited=new Set();
for(const P of perms)if(!visited.has(P.join())){
 const O=[...new Map(GA.map(g=>{const Q=act(P,g);return [Q.join(),Q]})).values()];
 O.forEach(Q=>visited.add(Q.join()));const c=new Uint16Array(1225);
 for(const Q of O)for(const i of cells(Q))c[i]++;
 C.set(P.join(""),c);
}
if(C.size!==46||visited.size!==5040)throw Error("orbits");

function liftCounts(C,b){
 const n=C.length,m=b.length;
 const rows=b.map((_,i)=>C.map((c,j)=>[j,c[i]]).filter(x=>x[1]));
 let nodes=0,tries=0;const solutions=[];
 const getcap=(c,b)=>c.reduce((k,v,i)=>v?Math.min(k,Math.floor(b[i]/v)):k,1e9);
 function rec(b, sol){
   nodes++;
   const cap=C.map(c=>getcap(c,b));let i0=-1,k0=Infinity,L0=null;
   for(let i=0;i<m;i++)if(b[i]){
     const arr=rows[i].filter(([j])=>cap[j]);if(arr.reduce((s,[j,w])=>s+cap[j]*w,0)<b[i])return null;
     const g=arr.reduce((p,[j])=>p*(cap[j]+1),1); if(g<k0){k0=g;i0=i;L0=arr;}
   }
   if(i0<0){solutions.push(sol);return null;}
   L0.sort((a,b)=>b[1]-a[1]);
   const tail=Array(L0.length+1).fill(0);for(let k=L0.length-1;k>=0;k--)tail[k]=tail[k+1]+L0[k][1]*cap[L0[k][0]];
   function go(k,b,sol){
    if(!b[i0])return rec(b,sol);
    if(tail[k]<b[i0])return null;
    const [j,w]=L0[k];const max=getcap(C[j],b);
    for(let h=Math.max(0,Math.ceil((b[i0]-tail[k+1])/w));h<=max;h++){
       tries++;const x=go(k+1,h?b.map((u,i)=>u-h*C[j][i]):b,h?[...sol,[j,h]]:sol);if(x)return x;
    }
    return null;
   }
   return go(0,b,sol);
 }
 const witness=rec(b,[]);return {solutions,nodes,tries};
}
function exact(P,lim=1e6,forced=[]){
 const C=P.map(cells), T=Array.from(desired), H=T.map(()=>[]);C.forEach((c,i)=>c.forEach(k=>H[k].push(i)));
 const active=T.map((_,k)=>H[k].length),blocked=new Int16Array(P.length);let nodes=0,halt=false;
 function kill(i){if(!blocked[i]++)for(const k of C[i])active[k]--;}
 function up(i){if(!--blocked[i])for(const k of C[i])active[k]++;}
 function f(sol){
  if(++nodes>lim){halt=true;return null;}
  let c=-1,s=1e9;
  for(let k=0;k<T.length;k++)if(T[k]){const h=active[k];if(h<T[k])return null;
   const z=T[k]===1?h:h*(h-1)/2;if(z<s){s=z;c=k;}
  }
  if(c<0)return sol;
  const A=H[c].filter(i=>!blocked[i]);
  function go(a,ss){
   if(T[c]===0)return f(ss);
   for(let b=a;b<A.length;b++){
    const i=A[b];if(blocked[i])continue;
    kill(i);for(const k of C[i])if(--T[k]===0)for(const r of H[k])kill(r);
    const ans=go(b+1,[...ss,i]);for(const k of C[i])if(T[k]++===0)for(const r of H[k])up(r);up(i);
    if(ans||halt)return ans;
   }
   return null;
  }
  return go(0,sol);
 }
 for(const R of forced)for(const k of cells(R)){if(--T[k]<0)return {nodes:0,halt:false};if(T[k]===0)for(const r of H[k])kill(r);}
 const sol=f([]);return {nodes,halt,sol:sol?.map(i=>P[i].join(""))};
}


const seenCells=new Set(), reps=[];
const cact=(i,[gi,gt])=>{
 const g=V.map(x=>gi.indexOf(x)+1);
 return 35*ID.get(idx(T[Math.floor(i/35)].map(x=>g[x-1])))+ID.get(idx(T[i%35].map(x=>gt[x-1])));
};
for(let i=0;i<1225;i++)if(!seenCells.has(i)){
 reps.push(i);for(const z of GA)seenCells.add(cact(i,z));
}
const keys=[...C.keys()];
const out=liftCounts(keys.map(k=>reps.map(i=>C.get(k)[i])),reps.map(i=>8*desired[i]));
const simple=out.solutions.filter(S=>S.every(([,n])=>n===1));
if(reps.length!==15||out.solutions.length!==12||simple.length!==3||out.nodes!==54||out.tries!==378)throw Error("invariant lift census");
const is=new Set(out.solutions.flatMap(S=>S.map(([i])=>i)));
const all=[...is].flatMap(i=>[...new Map(GA.map(g=>{const P=act([...keys[i]].map(Number),g);return [P.join(),P]})).values()]);
if(is.size!==16||all.length!==1204)throw Error("lift carrier");
const r=exact(all);if(r.sol||r.halt||r.nodes!==1694)throw Error("zero outsiders");
let nodes=0;
for(let i=0;i<keys.length;i++)if(!is.has(i)){
 const r=exact(all,1e6,[[...keys[i]].map(Number)]);
 if(r.sol||r.halt)throw Error("one outsider");
 nodes+=r.nodes;
}
if(nodes!==1614)throw Error("one-outsider node count "+nodes);
```
