# Re-sieve after scaling: the depth-118 four-driver optimum is one

The [named-layout result](./gilbreath-depth118-unit-witness-nearest-admissible-scale.md) is sharp at 63 for (6,26,30,54). But scale and admissibility do not commute. Across the entire original 24-site bank the optimum is **26** at (6,26,54,86), scale a−2, with drivers (17,26,4,4). If we impose the exact residue register only after scaling and allow any four even offsets from 2 through 144, the optimum is **1**. At a=41538374868278621028243970633760768, (10,22,34,42) gives (1,0,0,0), and passes every active prime in the [complete four-append register](./gilbreath-launch-minimal-missing-residue-register.md). There are seven minimizing layout-scale representations, corresponding to five distinct scaled tapes. Requiring four nonzero drivers raises the optimum to 7, attained at (6,18,26,30) and a+1, with (7,4,2,1).

The proof does not sweep enormous intervals or assume folds have known signs. Write c for the left edge of the successive absolute differences of the four unscaled half-gaps. Any first marked output expands along its boundary chain to the absolute value of G[0] minus k times the integer scale q, where k is a signed sum of the four entries of c, up to an overall sign. Thus an output at most 63 implies positive k and (G[0]−63)/k ≤ q ≤ (G[0]+63)/k. All those candidate integers are tested exactly with BigInt. To skip a candidate interval before that test, normalize by u/G[0], where u=10^9, and evaluate using floor(uG[j]/G[0]) and floor(u/k). Each starting value error is <1; the normalized scale differs from floor(u/k) by <2, so a boundary input of size at most 72 contributes error <144. Each absolute-difference layer at most doubles the larger input error. At seven layers the resulting error is <18432. Every normalized output at most 63 is less than one, so any approximate output >20000 is a rigorous rejection. Those approximate operations are still exact integer operations within the JavaScript safe range.

Replay checks 1,028,790 layouts, of which 10,626 belong to the old unscaled bank. There are 485 congruentially admissible layout-scale representations of cost at most 63 in the expanded bank. The test concerns a synthetic offset tape and says nothing about realization by consecutive primes. It demonstrates why ordering the scale choice and missing-residue tests matters even for the smallest possible positive integer budget.

```js
function run(){
const G=[332306998946228968225951765070086145n,166153499473114484112975882535043073n,249230249209671726169463823802564609n,207691874341393105141219853168803841n],P=[[2,1],[3,2],[5,3],[7,2],[11,4],[13,12],[17,4],[19,10],[23,10],[29,22],[31,22],[37,1,9],[41,5,6,38],[47,14,30,40,41]],Q=P.map(([p,...m])=>[p,m,Number(2n*G[0]%BigInt(p))]);
function wall(tape,v,s,A,Z,T){
 const ans=[];
 for(let t=0;t<7;t++){
  const y=[t<4?A(v[0]-T(tape[t])*s):null,null,null,null];
  for(let j=1;j<4;j++)if(v[j-1]!==null&&v[j]!==null)y[j]=A(v[j-1]-v[j]);
  if(t>=3){const w=y[t-3];if(w>Z)return null;ans.push(w)}
  v=y;
 }
 return ans;
}
const u=1000000000n,base=G.map(g=>Number(u*g/G[0])),B=63n,stamp=new Int32Array(289);
const allowed=Array.from({length:145},(_,j)=>Q.slice(0,11).every(([p,[m],z])=>(z+j)%p!==m));
let count=0,old=0,near=0,passed=0,winners=[];
for(let a=1;a<=69;a++)for(let b=a+1;b<=70;b++)for(let c=b+1;c<=71;c++)for(let d=c+1;d<=72;d++){
 const x=a,y=b-a,z=c-b,w=d-c,A=Math.abs(y-x),C=Math.abs(z-y),D=Math.abs(w-z),F=Math.abs(C-A),E=Math.abs(Math.abs(D-C)-F);
 const tape=[x,A,F,E],o=[2*a,2*b,2*c,2*d],orig=o.every(j=>allowed[j]);
 count++;if(orig)old++;
 for(let s=0;s<8;s++){
 const k=Math.abs(x+(s&1?A:-A)+(s&2?F:-F)+(s&4?E:-E));
 if(!k||stamp[k]===count)continue;stamp[k]=count;
 if(!wall(tape,base,Math.floor(1e9/k),Math.abs,20000,Number))continue;
 near++;
 const v=BigInt(k);
 for(let q=(G[0]-B+v-1n)/v;q<=(G[0]+B)/v;q++){
 const out=wall(tape,G,q,x=>x<0n?-x:x,B,BigInt);if(!out)continue;
 if(Q.some(([p,m,z])=>{const r=Number(q%BigInt(p));return m.every(l=>o.some(j=>(z+j*r)%p===l))}))continue;
 passed++;winners.push([o,String(q),out.map(Number),orig]);
 }
 }
}
return {count,old,near,passed,winners};
}
const r=run(),score=w=>Math.max(...w[2]);
const min=(rows)=>Math.min(...rows.map(score));
const win=r.winners.filter(w=>score(w)===1);
const tapes=new Set(win.map(([o,q])=>o.map(x=>String(BigInt(x)*BigInt(q))).join(",")));
if(r.count!==1028790||r.old!==10626||r.passed!==485||
   min(r.winners)!==1||win.length!==7||tapes.size!==5||
   min(r.winners.filter(w=>w[3]))!==26||
   min(r.winners.filter(w=>w[2].every(Boolean)))!==7) throw Error("replay");
```
