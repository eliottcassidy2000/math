# Four virtual predecessors audit the 58-label bank

Use the deepest capped Rule 90 windows and wheel-admissible one-predecessor model of [Weil](https://github.com/eliottcassidy2000/math/blob/7eafcf23eb1183b38a0496e7c4a219cc8def049c/research/weil_gilbreath_cap14_one_predecessor_erasure_checksum_20261214.md). In this note context y means prepend full gap 2y; y=0 denotes no prepend. A panel must witness **every** collision edge of the union graph, so it certifies the same checksum criterion for all legal contexts.

| Labels | Minimum panel size | Panel with least possible maximum y at that size | First y bound that sees all edges, regardless of panel size |
| --- | ---: | --- | ---: |
| 56 | 6 | 0, 28, 30, 70, 75, 84 | 84 |
| 57 | 4 | 0, 40, 79, 84 | 84 |
| 58 | 4 | 9, 84, 87, 219 | 87 |

At 58, the earlier all-edge horizon 87 requires five contexts; four are impossible even at 218. This separates the largest individual first witness from the largest predecessor in a smallest jointly sufficient panel. A panel is a set of tests, not a claim that a prime run simultaneously has those predecessors.

## The degree cost survives transport

With the earlier gap known only to the decoder, a single erasure-marked polynomial at the **minimum** tap counts (seven at 57, six at 58) requires exactly degree **three** at both sizes, even though quadratics separately for each named loss suffice on some optimal banks. At 57 there are 4,974 optimal tap banks for unrestricted named-erasure Boolean checksums; 1,470 admit a separate quadratic for every named loss, and **none** admit a joint quadratic. One such bank is 0,1,6,36,40,165,166. At 58 the unique optimal bank is 3,4,78,90,165,166, and it has the same local/joint split. Degree three suffices by switching with a one-hot indicator after choosing the local quadratics, including a quadratic for the no-loss case on the two displayed local witnesses. The verification also tests joint cubic existence directly.

## Completeness of the audit

For each trusted-fiber collision, enumerate the stopped integer fold on one candidate predecessor at a time, marking an edge only for a common admissible context. At the old left-edge sum plus seven, arithmetic stabilizes. For the panel lower bound we even permit one optimistic synthetic context that collects *all* stationary tail edges, ignoring any conflicts in their residue conditions. Thus enumerating contexts below the largest stationarity threshold together with this one optimistic context cannot overstate the minimum panel size. The explicit legal panels meet the lower bounds. Above the individual horizon, retaining actual wheel compatibility is necessary to find the smallest maximum gap for a minimum-size panel.

For the degree claim, use the difference columns on the union of the transported edges, not one context at a time. Two-bit difference supports force four taps; the replay exhausts their minimum-size supersets. The affine patches selected by a one-hot indicator cost one degree, exactly as in the [untransported gluing test](https://github.com/eliottcassidy2000/math/blob/381edfd15613c45c51d767aa2676c942b6e30513/research/nemenyi_gilbreath_cap14_erasure_degree_gluing_20261214.md). Compare the [two-predecessor counterexample](https://github.com/eliottcassidy2000/math/blob/c768a3ebff23a64668dc06126c3db9adb9448152/research/fermat_gilbreath_pascal_predecessor_moments_20261214.md): the four-context certificate is complete for one predecessor only, not for two, a full history, or an actual prime-2 wall.

## Replay

Start with the prefix of the [transport replay](https://github.com/eliottcassidy2000/math/blob/bc9370e9d8bbbce45c0bf1f1b41886e9712517ab/research/replay_gilbreath_cap14_suffix_transfer_across_predecessor_20261214.js) ending just before its top-level `const C={}`, then append this. The graph construction is the one in Weil's proof; all panels use actual positive y values, not the optimistic synthetic tail.

```js

const res=[];
for(const [n,k,d,j] of [[56,11,43,0],[57,10,44,1],[58,7,44,3]]){
 const {G,R,pairs}=haz(S,n,k,d,j), Z=G.map(init), X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
 const L=G.map(g=>{let a=g.slice(0,-1),b=[];while(a.length){b.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return b;});
 const total=g=>g.reduce((a,b)=>a+b,0);
 const H=pairs.map(([a,b])=>{const B=7+Math.max(total(L[a]),total(L[b]));const bb=(i,y)=>L[i].reduce((x,p)=>Math.abs(x-p),y);
   const W=Array.from({length:B},(_,k)=>k+1).filter(y=>read(step(Z[a],bb(a,y))).join()!==read(step(Z[b],bb(b,y))).join());
   return {a,b,base:read(Z[a]).join()!==read(Z[b]).join(),W,J:W.filter(y=>y===B||pass(G[a],y)&&pass(G[b],y)),B};});
 res.push({n,X,H});}



function panel(n,X,H){
const E=H.filter(v=>v.base||v.J.length), span=Math.max(...E.map(v=>v.B));
const G=X.map(x=>Array.from({length:x.length/3},(_,i)=>x[i*3]+2*x[i*3+1]+4*x[i*3+2]));
const wheel=[];for(let p=2;p<=n+1;p++)if(!wheel.some(q=>p%q===0))wheel.push(p);
const forbid=G.map(g=>{const a=[0];for(const v of g)a.push(a.at(-1)+2*v);return wheel.map(p=>{const z=new Set(a.map(t=>t%p));return z.size===p-1?Array.from({length:p},(_,v)=>v).find(v=>!z.has(v)):null;});});
const pass=(i,y)=>forbid[i].every((c,j)=>c===null||c!==(wheel[j]-2*y%wheel[j])%wheel[j]);
const mask=(y,legal)=>E.reduce((z,{a,b,B,W,base},i)=>z|((y===0?base:W.includes(Math.min(y,B))&&(!legal||pass(a,y)&&pass(b,y)))?1n<<BigInt(i):0n),0n);
const all=(1n<<BigInt(E.length))-1n, masks=[];let cum=0n;
for(let y=0;y<=2*span;y++){const v=mask(y,true);masks.push([y,v]);cum|=v;if(cum===all)break;}
const ones=new Map();
for(const [y,m] of masks)if(m&&!ones.has(m))ones.set(m,y);
const reduced=[...ones].filter(([u])=>![...ones.keys()].some(v=>u!==v&&(u&v)===u));
const lower=new Map();
for(let y=0;y<=span;y++){const m=mask(y,y<span);if(m&&!lower.has(m))lower.set(m,y);}
function cover(states){
 const a=[...states];let best=null;
 function go(v,s){
 if(v===all){if(!best||s.length<best.length)best=s;return;}
 if(best&&s.length+1>=best.length)return;
 let opts;
 for(let i=0;i<E.length;i++)if(!(v>>BigInt(i)&1n)){
  const z=a.filter(([m])=>m>>BigInt(i)&1n);
  if(!opts||z.length<opts.length)opts=z;
 }
 for(const [m,y] of opts)go(v|m,[...s,y]);
 }go(0n,[]);return best;}

const capped=B=>new Map(Array.from({length:B+1},(_,y)=>[mask(y,true),y]));
const upper=n===58?cover(capped(219)):cover(reduced), before=n===58?cover(capped(218)):null;
return {n,span,horizon:masks.at(-1)[0],small:cover(reduced),lower:cover(lower),upper,before};
}
function joint(n,X,E){
function sys(T,degree,erased,shared){
 const n=T.length,C=1<<n,tar=1n<<BigInt(C), basis=[];
 if(degree===0){
 const par=Array.from({length:C},(_,i)=>i),col=Array(C).fill(0);
 function get(u){if(par[u]===u)return [u,0];const [r,c]=get(par[u]);col[u]^=c;par[u]=r;return [r,col[u]];}
 for(const e of erased)for(const [a,b] of E){const z=i=>T.reduce((v,p,j)=>p===e?v:v|(X[i][p]<<j),0);const [r,c]=get(z(a)),[s,d]=get(z(b));if(r===s){if(c===d)return false;}else{par[r]=s;col[r]=c^d^1;}}return true;
 }
 const mons=Array.from({length:C-1},(_,i)=>i+1).filter(m=>m.toString(2).replace(/0/g,'').length<=degree);
 for(const e of erased)for(const [a,b] of E){
 const z=i=>T.reduce((v,p,j)=>p===e?v:v|(X[i][p]<<j),0),u=z(a),v=z(b);
 let w=mons.reduce((w,m,j)=>((u&m)===m)!==((v&m)===m)?w|(1n<<BigInt(j)):w,tar);
 for(let j=0;j<mons.length;j++)if((w>>BigInt(j))&1n){if(basis[j])w^=basis[j];else{basis[j]=w;w=0n;break;}}
 if(w===tar)return false;
 }return true;
}
function poly(T,D,ee,mode){
 const cols=[];
 for(let m=1;m<1<<T.length;m++)if(m.toString(2).replace(/0/g,"").length<=D)cols.push([m,-1]);
 if(mode)for(const e of T)for(let m=1;m<1<<T.length;m++)if((m&(1<<T.indexOf(e)))===0&&m.toString(2).replace(/0/g,"").length<D)cols.push([m,e]);
 const basis=[];
 for(const e of ee)for(const [a,b] of E){
  const z=i=>T.reduce((v,p,j)=>p===e?v:v|(X[i][p]<<j),0),u=z(a),v=z(b);
  let w=cols.reduce((w,[m,tag],i)=>(tag===-1||tag===e)&&(((u&m)===m)!==((v&m)===m))?w|1n<<BigInt(i):w,1n<<BigInt(cols.length));
  for(let i=0;i<cols.length;i++)if((w>>BigInt(i))&1n){if(basis[i])w^=basis[i];else{basis[i]=w;w=0n;break;}}
  if(w)return null;
 }
 let x=0n;for(let i=cols.length-1;i>=0;i--)if(basis[i]){
  let v=basis[i]>>BigInt(cols.length), b=basis[i]&x;while(b){b&=b-1n;v^=1n;}x|=v<<BigInt(i);
 }
 return cols.filter((_,i)=>x>>BigInt(i)&1n);
}


const core=n===57?[0,1,165,166]:[3,4,165,166], D=E.map(([a,b])=>X[a].flatMap((v,p)=>v===X[b][p]?[]:[p]));
const free=X[0].map((_,i)=>i).filter(p=>!core.includes(p));const ss={sets:0,nonlin:0,quad:0,joint:0,qt:null,jt:null,profiles:{}};
function process(T){
 if(D.some(v=>v.filter(p=>T.includes(p)).length<2))return;
 ss.sets++;if(!T.every(e=>sys(T,0,[e])))return;ss.nonlin++;
 const non=T.filter(e=>!sys(T,2,[e]));
 const k=non.length; ss.profiles[k]=(ss.profiles[k]??0)+1;
 if(k)return;ss.quad++;ss.qt??=T;
 if(poly(T,2,[-1,...T],true)){ss.joint++;ss.jt??=T;}
}
for(let i=0;i<free.length;i++)for(let j=i+1;j<free.length;j++){
 if(n===58)process([...core,free[i],free[j]]);
 else for(let k=j+1;k<free.length;k++)process([...core,free[i],free[j],free[k]]);
}
return ss;}
const assert=x=>{if(!x)throw Error("certificate failed")};
for(const {n,X,H} of res){
 const a=panel(n,X,H);
 assert(a.horizon===(n===58?87:84)&&a.lower.length===(n===56?6:4)&&a.upper.length===a.lower.length);
 if(n===58)assert(a.before.length===5&&a.upper.includes(219));
 if(n===56){console.log(a);continue;}
 const E=H.filter(x=>x.base||x.J.length).map(x=>[x.a,x.b]), j=joint(n,X,E);
 assert(j.nonlin===(n===57?4974:1)&&j.quad===(n===57?1470:1)&&j.joint===0);
 const T=n===57?[0,1,6,36,40,165,166]:[3,4,78,90,165,166];
 function poly(T,D,ee,mode){
 const cols=[];
 for(let m=1;m<1<<T.length;m++)if(m.toString(2).replace(/0/g,"").length<=D)cols.push([m,-1]);
 if(mode)for(const e of T)for(let m=1;m<1<<T.length;m++)if((m&(1<<T.indexOf(e)))===0&&m.toString(2).replace(/0/g,"").length<D)cols.push([m,e]);
 const basis=[];
 for(const e of ee)for(const [a,b] of E){
  const z=i=>T.reduce((v,p,j)=>p===e?v:v|(X[i][p]<<j),0),u=z(a),v=z(b);
  let w=cols.reduce((w,[m,tag],i)=>(tag===-1||tag===e)&&(((u&m)===m)!==((v&m)===m))?w|1n<<BigInt(i):w,1n<<BigInt(cols.length));
  for(let i=0;i<cols.length;i++)if((w>>BigInt(i))&1n){if(basis[i])w^=basis[i];else{basis[i]=w;w=0n;break;}}
  if(w)return null;
 }
 let x=0n;for(let i=cols.length-1;i>=0;i--)if(basis[i]){
  let v=basis[i]>>BigInt(cols.length), b=basis[i]&x;while(b){b&=b-1n;v^=1n;}x|=v<<BigInt(i);
 }
 return cols.filter((_,i)=>x>>BigInt(i)&1n);
}

 assert([-1,...T].every(e=>poly(T,2,[e],false)));
 assert(poly(T,3,[-1,...T],true));
 console.log(a,j);
}
```
