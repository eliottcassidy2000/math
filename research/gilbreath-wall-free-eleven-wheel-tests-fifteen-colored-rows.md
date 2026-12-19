# Eleven wheel predicates and just fifteen off-wall color rows

On the measured 8,192-gap Gilbreath panel, the [sharp eleven wheel predicates](https://github.com/eliottcassidy2000/math/blob/dbb9be813590dcbca95bb7aa04cba48ae1d3aaf1/research/gilbreath-wall-free-eleven-individual-wheel-predicates.md) work with **off-wall colors only through difference row 15**, not 64. This gives all 8,191 later wall depths without measuring any wall color or any exact gap or prime anchor beyond the starting 3. The available inputs are positivity, cap 36, all source colors modulo 8, off-wall colors modulo 8 in rows 1–15, and the named small-prime screening predicates.

Every one of the 19 previously optimal predicate banks still works. The existing splice witnesses match even the larger color bank, so they prove the same minimum of 11 predicates among cuts 1–9 and testing primes 3,5,7. The separate model of six bundled cuts also retains all 15 optimal banks. One 11-test choice is

    cut 1: 3
    cut 3: 3
    cut 4: 3
    cut 5: 3,5,7
    cut 6: 3
    cut 7: 3
    cut 8: 5,7
    cut 9: 5

## Why the two certificates compose

1. Truncate the early exact append scan to the first 15 diagonal levels. It compares only the supplied off-wall colors, applies the wheel at the named cuts, and records both the first three source labels and a flag for any wall value greater than one. Merge only if these marks, the retained diagonal, and the relevant wheel phase agree. No prime value is measured. By prefix 32, each of the 19 banks leaves only seed (1,1,2) and no bad flag. Seventeen already do so by prefix 29, including the bank above (peak 1,199 states); none does so at prefix 28.
2. Recover every missing **early wall color** from source parity. Once its height is known to be in {0,1}, that parity uniquely specifies the integer height. The parity is the XOR of the source parities on the binary submasks of the depth, since absolute differences agree with Pascal XOR modulo two. Thus the [27-upgrade sparse tail](https://github.com/eliottcassidy2000/math/blob/a73eeed3e3538685d3f74e0f8d3d8dd46b36b30b/04-computation/gilbreath-wall-only-27-full-panel-replay.js) receives exactly the inputs it previously got from supplied early wall colors and a fixed seed. Here both are deduced. Its two-row continuation certifies the full finite wall with no colors supplied after row 15. There is no claim of a full binary reset at row 81 for this sparse schedule.

Separately applying the same prefix-32 scan to each of the 15 six-cut banks certifies their seed and early wall inputs as well. The cut and predicate sharpness statements do not prove that 15 colored rows is minimal, and they do not settle Gilbreath's conjecture on the infinite prime tape.

## Allowing cut 10

The [10-test optimum on cuts 1–10](https://github.com/eliottcassidy2000/math/blob/607cabe92371164a086bff13d27da72b67e7a112/research/littlewood-gilbreath-eleven-individual-wheel-tests.md) also survives the smaller color bank. Its displayed 10-predicate example (mask 149181008) certifies the same seed and all fifteen early heights by append 29, with peak 3,528 states. The tail is unchanged. The previous 61 splice witnesses match the larger color bank, so they keep ten sharp in this expanded menu. This does not census all twelve expanded-menu optima with the smaller color bank.

## Replay

The prime sieve stages the observed residues. It does not supply exact gaps to either verifier or use a measured wall height. The short scan and then the independent full tail replay use the inputs stated above.
```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=15, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function scan(K,bank,track) {
 let data=[], live=[{d:[],prime:3,bad:false,first:[]}], max=1, row64=0;
 const last=bank>>>27?10:9;
 for(let n=1;n<=K;n++){
   data=step(data,actual[n-1]); const next=new Map();
   for(const {d,prime,bad,first} of live) for(let u=data[0]%8||8;u<=36;u+=8) {
     const p=prime+2*u;
     if(n<=last&&P.some((q,j)=> (bank&(1<<(3*(n-1)+j)))&&p!==q&&p%q===0))continue;
     const f=step(d,u);
     if(f.some((x,j)=>j!==0&&n!==j+1&&((x-data[j])%8!==0))) continue;
     const danger=track&&(bad||(n<=D+1&&f.at(-1)>1));
     if(n>D+1) row64=Math.max(row64,f[D]);
     const phase=n>=last?0:p<=7?p:7+p%105+1;
     const z=n<=3?[...first,u]:first;const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger)+"|"+z;
     if(!next.has(key)) next.set(key,{d:f,prime:n>=last?0:p,bad:danger,first:z});
   }
   live=[...next.values()]; if(!live.length) throw Error("lost measured tape");
   max=Math.max(max,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,max,row64,first:[...new Set(live.map(x=>x.first.join()))]};
}

const optima=[14703193,14711369,29383257,29413977,29512281,46453329,46453569,46461505,48623632,48623680,48623744,48624128,96490073,96752201,96997977,113529417,113562177,114037569,115724800];
const hasSeed=z=>z.bad===0&&z.first.join()==="1,1,2";
if(!optima.every(b=>hasSeed(scan(32,b,true))))throw Error("lost optimum");
const bundles=[[1,2,3,4,5,8],[2,3,4,5,6,8],[1,2,4,5,7,8],[1,3,4,5,7,8],[2,4,5,6,7,8],[3,4,5,6,7,8],[1,2,3,5,8,9],[2,3,5,6,8,9],[1,3,4,7,8,9],[1,3,5,7,8,9],[1,4,5,7,8,9],[3,4,6,7,8,9],[2,5,6,7,8,9],[3,5,6,7,8,9],[4,5,6,7,8,9]];
if(!bundles.every(b=>hasSeed(scan(32,b.reduce((m,i)=>m|(7<<(3*(i-1))),0),true))))throw Error("lost bundle optimum");
const short=optima.filter(b=>hasSeed(scan(29,b,true)));
if(short.length!==17||optima.some(b=>hasSeed(scan(28,b,true))))throw Error("early frontier");
const best=46461505,early=scan(29,best,true);
if(!hasSeed(early)||early.max!==1199)throw Error("early handoff");
const cut10=scan(29,149181008,true);
if(!hasSeed(cut10)||cut10.max!==3528)throw Error("cut-ten handoff");
function firstWallParity(t,source){
 let v=0;for(let m=t;;m=(m-1)&t){v^=source[m]&1;if(!m)return v;}
}
// The 27 prescribed upgrades end at row 27; the rest is a rolling two-level pass.
const schedule=[[16,0,3],[16,12,15],[16,13,4],[17,0,6],[17,10,15],[17,11,16],[18,0,4],[18,9,16],[18,10,5],[19,0,6],[19,5,16],[19,9,5],[20,0,6],[20,8,8],[21,0,11],[21,7,8],[22,0,8],[22,6,9],[23,0,12],[23,5,13],[24,0,8],[24,4,11],[25,0,12],[25,3,12],[26,0,16],[26,2,16],[27,0,13]];
function prepare(colorCut,schedule){
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<=colorCut;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=i===0?firstWallParity(t,a):ar[i]&7;}rows.push(r);}

function narrow(depth,passes){
 const S=rows.slice(0,depth+1).map((row,t)=>Uint8Array.from(row,c=>{
  let m=(1<<(Math.floor((36-c)/8)+1))-1;
  return t===0&&c===0?m&~1:m;
 }));
 const pos=[0,1,2], upper=x=>31-Math.clz32(x),lower=x=>31-Math.clz32(x&-x);
 function sweep(t){
  let ch=0,R=rows[t-2],T=rows[t-1],V=rows[t], A=S[t-2],B=S[t-1],C=S[t];
  for(let i=0;i<V.length;i++){
    let a=A[i],b=A[i+1],d=A[i+2],e=B[i],f=B[i+1],g=C[i], pa=0,pb=0,pd=0,pe=0,pf=0,pg=0;
    for(let aa=a;aa;aa&=aa-1){const ia=lower(aa),x=R[i]+8*ia;
     for(let bb=b;bb;bb&=bb-1){const ib=lower(bb),y=R[i+1]+8*ib,z=Math.abs(x-y);
      if((z&7)!==T[i]||!(e>>(z>>3)&1))continue;
      for(let dd=d;dd;dd&=dd-1){const id=lower(dd),w=R[i+2]+8*id,h=Math.abs(y-w),v=Math.abs(z-h);
       if((h&7)!==T[i+1]||!(f>>(h>>3)&1)||(v&7)!==V[i]||!(g>>(v>>3)&1))continue;
       pa|=1<<ia;pb|=1<<ib;pd|=1<<id;pe|=1<<(z>>3);pf|=1<<(h>>3);pg|=1<<(v>>3);
      }
     }
    }
    if(!pg)throw Error('empty exact cone');
    if(pa!==a||pb!==b||pd!==d||pe!==e||pf!==f||pg!==g){
      ch++; A[i]=pa;A[i+1]=pb;A[i+2]=pd;B[i]=pe;B[i+1]=pf;C[i]=pg;
    }
  }
  return ch;
 }
 let changes=[];
 for(let p=0;p<passes;p++){let n=0;
  for(let t=2;t<=depth;t++)n+=sweep(t);
  for(let t=depth;t>=2;t--)n+=sweep(t);
  changes.push(n);if(!n)break;
 }
 return {S,l:S.map((row,t)=>Uint8Array.from(row,(m,i)=>rows[t][i]+8*lower(m))),u:S.map((row,t)=>Uint8Array.from(row,(m,i)=>rows[t][i]+8*upper(m))),changes};
}
const {S}=narrow(Math.min(16,colorCut),15);
const vals=Array.from({length:8},(_,c)=>Array.from({length:32},(_,m)=>[0,1,2,3,4].filter(i=>(m>>i)&1).map(i=>8*i+c)));
function run(depth,initial){
 const Q=[initial];const sz=depth+1,edge=new Uint8Array(sz*sz);
 function gate(t,i){
  const c=rows[t][i],prev=Q[t-1],r=rows[t-1],a=vals[r[i]][prev[i]],b=vals[r[i+1]][prev[i+1]];
  let out=0;
  for(const x of a)for(const y of b){const z=Math.abs(x-y);if((z&7)===c)out|=1<<(z>>3);}
  const d=Math.min(depth,t);
  if(d<=1||!(out&(out-1)))return out;
  const s=t-d;let m=0;
  function go(j){
   const at=i+j;
   for(const x of vals[rows[s][at]][Q[s][at]]){
    let v=x,valid=true;edge[j*sz]=v;
    for(let k=1;k<=j;k++){
     v=Math.abs(v-edge[(j-1)*sz+k-1]);const l=at-k;
     if(k<d&&((v&7)!==rows[s+k][l]||!(Q[s+k][l]&(1<<(v>>3))))){valid=false;break;}
     edge[j*sz+k]=v;
    }
    if(!valid)continue;
    if(j===d){if((v&7)===c){m|=1<<(v>>3);if(m===out)return true;}}
    else if(go(j+1))return true;
   }
   return false;
  }
  go(0);return m;
 }
 for(let t=1;t<rows.length;t++){
  let up=0;const v=new Uint8Array(K-t);
  for(let i=0;i<v.length;i++){
   const q=gate(t,i)&(S[t]?.[i]??31);if(!q)throw Error("empty");
   if(i===0&&(q!==1||rows[t][0]>1))return {bad:t};
   v[i]=q;up=Math.max(up,rows[t][i]+8*(31-Math.clz32(q)));
  }
  Q.push(v);
  if(up<=1)return {reset:t,Q};
 }
 return {Q};
}




function direct(full,D,d0,wh){
 const W=d0+1,edge=new Uint8Array(W*W),P=full.Q.slice(0,D+1).map((row,t)=>Array.from(row,(m,i)=>vals[rows[t][i]][m]));
 const H=Array(d0+1).fill(0),at=new Map(wh.map(([t,i,d])=>[t*K+i,d]));
 let trials=0;
 function sub(t,i,d,top){
  if(d===1||top.length===1)return top;
  const s=t-d,found=new Set();trials++;
  function feed(j){
   const at=i+j;
   choices:for(const x of P[s][at]){
    let v=x;edge[j*W]=x;
    for(let h=1;h<=j;h++){
     v=Math.abs(v-edge[(j-1)*W+h-1]);if(h<d&&!P[s+h][at-h].includes(v))continue choices;
     edge[j*W+h]=v;
    }
    if(j===d){if(top.includes(v)){found.add(v);if(found.size===top.length)return true;}}
    else if(feed(j+1))return true;
   }
   return false;
  }
  feed(0);return [...found];
 }
 for(let t=D+1;t<350;t++){
  const Q=new Array(K-t);let max=0;
  for(let i=0;i<Q.length;i++){
   const A=P[t-1];let top=new Set();
   for(const a of A[i])for(const b of A[i+1])top.add(Math.abs(a-b));top=[...top];
   const d=at.get(t*K+i)||2,out=sub(t,i,d,top);if(!out.length)throw Error("empty");
   H[d]++;Q[i]=out;for(const v of out){if(i===0&&v>1)return {fail:t,v};max=Math.max(max,v);}
  }
  P[t]=Q;if(t===27)return [P[26],P[27]];
 }
 throw Error("no reset");
}

const I=S[0].slice();I[0]=I[1]=I[2]=1;
const R=run(12,I);if(!R.Q||R.Q.length!==colorCut+1)throw Error("colored run");
return direct(R,colorCut,16,schedule);

}
function long(seed){
 const depth=2,H=36,K=8192;
  const W=20, tag=new Int32Array(H+1),L=tag.slice(),R=tag.slice(), tmp=new Uint8Array(H+1);let step=0;
 let a0=new Uint8Array(K*W),a1=a0.slice(),a2=a0.slice(), l0=new Uint8Array(K),l1=l0.slice(),l2=l0.slice();
 let bits=0,bad=0,zeros=0;

 const copy=(x,a,l)=>x.forEach((row,i)=>{l[i]=row.length;row.forEach((v,j)=>a[i*W+j]=v);});
 copy(seed[0],a0,l0);copy(seed[1],a1,l1);
 for(let t=28;t<K;t++){
  for(let i=0;i<K-t;i++){
   const x=i*W,y=x+W,z=y+W;let n=0;++step;
   for(let j=0;j<l1[i];j++)for(let k=0;k<l1[i+1];k++){
    let d=Math.abs(a1[x+j]-a1[y+k]);if(tag[d]!==step){tag[d]=step;tmp[n++]=d;}
   }
   if(depth===2&&t>=2&&n>1){
    for(let j=0;j<l1[i];j++)L[a1[x+j]]=step;
    for(let j=0;j<l1[i+1];j++)R[a1[y+j]]=step;
    let left=n;
    all:for(let j=0;j<l0[i+1];j++)for(let k=0;k<l0[i];k++){
     let d=Math.abs(a0[x+k]-a0[y+j]);if(L[d]!==step)continue;
     for(let b=0;b<l0[i+2];b++){
      const e=Math.abs(a0[z+b]-a0[y+j]);if(R[e]!==step)continue;
      const f=Math.abs(d-e);if(tag[f]===step){tag[f]=-step;if(!--left)break all;}
     }
    }
    let w=0;for(let j=0;j<n;j++)if(tag[tmp[j]]===-step)tmp[w++]=tmp[j];n=w;
   }

   let mx=0;
   for(let j=0;j<n;j++){const v=tmp[j];a2[x+j]=v;mx=Math.max(mx,v);}
   if(!n)throw Error("empty");
   l2[i]=n;if(i===0&&mx>1)return {fail:t,mx};
  }
  [a0,a1,a2]=[a1,a2,a0];[l0,l1,l2]=[l1,l2,l0];
 }
 return {verified:8191};
}

const r=long(prepare(15,schedule));
if(r.verified!==8191)throw Error(JSON.stringify(r));
console.log({early, ...r});

```
