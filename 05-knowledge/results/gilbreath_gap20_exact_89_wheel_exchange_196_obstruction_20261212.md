# Exact 89-wheel exchange still does not connect the peaks at 196 sites

Extend the [197-site exact-wheel obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797072897934159) by one full layer. Use the same orientation, six base words and 208-site envelope. The vertices are **exact survivor sets** of the fixed wheel through 89, with at least 196 retained sites. An edge inserts, deletes or swaps one retained site. **The two peak components still contain 5 and 26 peaks.** Any exact-wheel route between them must drop to at most 195 sites if it exists.

| Restrictions on intermediate sets | Distinct sets | Peak component sizes |
|---|---:|---|
| At least one of the six original bases | 170,696 | 5,26 |
| All six original bases | 124,704 | 5,26 |
| All six bases and binary depth at most 16 | 121,663 | 5,26 |

The first count includes the 39,362 sets already at 197–200 sites, so the new size-196 layer has 131,334 sets. The result is a fixed-wheel restriction, not an obstruction in the admissible-subset exchange graph, and not in the larger wheel with auxiliary primes. In particular it can coexist with the [two-prime lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797072985879609) realizing cross-component geodesics at 198 sites.

## Completeness of the omission-key test

For each prime up to 89 choose the residue class to delete, including the choice of an empty class in the envelope. Track the union of the omitted sites. An intermediate mask with over 12 omissions cannot shrink later, and an entire base once hit cannot become complete again. So exactly the masks of interest survive. Distinct residue-choice multiplicities are irrelevant to this exchange question. The code processes primes in order and stores each union once.

For every survivor mask M, make one key M minus {x} for every x in M. If the key is itself a survivor, it is adjacent by insertion of x. All masks having the same key differ by one swap, so they form a clique; a star at the first such mask suffices for connected components. Conversely every permitted insertion, deletion, or swap is recovered by these keys. The code uses exact base-36 strings for the integer masks; these are injective encodings, not probabilistic hash certificates. Union-find then reads the peak components. The depth cut, where used, is the literal first binary absolute-difference row.

The result leaves the floor-195 and deeper route questions open. It does not assert that primes realize any of the templates.

```js
console.log((()=>{
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const left=[263,275],right=[[540,560],[540,564],[542,560]];
const ps=[];for(let q=2;q<=3000;q++)if(ps.every(p=>q%p))ps.push(q);
const sort=a=>a.sort((x,y)=>x-y);
const sites=(x,y)=>sort([...core,x,...y]);
const word=s=>s.slice(1).map((v,i)=>String.fromCharCode(48+v-s[i])).join("");
const rp=w=>[...w].reverse().join("");
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function literal(w,j=w.length-1){let a=[...w].map(c=>c.charCodeAt(0)-48);while(j--)a=diff(a);return a;}
function holes(s,q){return q-new Set(s.map(x=>x%q)).size;}
const admissible=s=>ps.every(q=>q===2||q>s.length||holes(s,q)>0);
const S=left.flatMap(x=>right.map(y=>sites(x,y))),A=S.map(word),W=A.concat(A.map(rp));

const U0=Array.from({length:738},(_,i)=>i);
const holeset=(set,p)=>{const a=new Set(set.map(x=>x%p));return Array.from({length:p},(_,j)=>j).filter(r=>!a.has(r));};
const forced=ps.filter(p=>p>2&&holeset(S[0],p).length===1);
const U=U0.filter(x=>forced.every(p=>x%p!==holeset(S[0],p)[0]));
const R=ps.filter(p=>p>2&&p<=U.length&&holeset(U,p).length===0);

const M=S.map(s=>new Set(s));
const ids=U.map((_,i)=>1n<<BigInt(i)), packed=S.map(s=>{
 const a=new Set(s);return U.reduce((x,u,i)=>a.has(u)?x|ids[i]:x,0n);
});
const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n;};
const WW=R.map(p=>Array.from({length:p},(_,j)=>U.reduce((m,i,k)=>i%p===j?m|ids[k]:m,0n)));
function omissions(k){
 const B=new Set();
 function go(i,m){
  if(pop(m)>k||packed.every(s=>(s&m)!==0n))return;
  if(i===WW.length){B.add(m);return;}
  for(const a of WW[i])if(packed.some(s=>(s&(m|a))===0n))go(i+1,m|a);
 }
 go(0,0n);
 return B;
}
function full(k){
 const D=omissions(k), E=new Set();
 const keep=m=>packed.some(s=>(s&m)===0n);
 function ext(i,m,n){
  if(n===0){E.add(m);return;}
  for(;i<U.length;i++)if(!(m&ids[i])&&keep(m|ids[i]))ext(i+1,m|ids[i],n-1);
 }
 for(const d of D)ext(0,d,k-pop(d));
 return E;
}

const p32=Array.from({length:7},(_,j)=>U.map((_,i)=>i>>5===j?1<<(i&31):0));
const a=new Int32Array(208);
function entry(m){
 let n=0,prev=-1,H=0;
 for(let j=0,q=m;j<7;j++,q>>=32n){
  const b=Number(q&4294967295n);
  for(let i=32*j;i<Math.min(U.length,32*(j+1));i++)if(!(b&p32[j][i])){
   if(prev>=0){a[n++]=U[i]-prev;H|=a[n-1];}prev=U[i];
  }
 }
 for(let d=0;;d++){
  if(H<2)return d;
  H=0;n--;
  for(let i=0;i<n;i++){const x=a[i]-a[i+1];a[i]=(x^(x>>31))-(x>>31);H|=a[i];}
 }
}

const primes=ps.filter(p=>p>2&&p<=89);
let Mledger=[[0n,0]];
const trace=[];
for(const p of primes){
 const masks=Array(p).fill(0n);for(let i=0;i<U.length;i++)masks[U[i]%p]|=ids[i];
 const from=Array.from({length:p},(_,j)=>j).filter(j=>S.some(q=>q.every(x=>x%p!==j)));
 const next=new Map();

 for(const [m,k] of Mledger)for(const j of from){const v=m|masks[j],t=k+pop(v^m);if(t>12||packed.every(x=>(x&v)!==0n))continue;const s=v.toString(36);if(!next.has(s))next.set(s,[v,t]);}
 Mledger=[...next.values()];trace.push([p,Mledger.length]);
}
const ledger=new Map(Mledger);

const peak=Mledger.filter(([m,t])=>t===8).map(([m])=>m);
const group=(maxDepth,allBases)=>{
 const rows=Mledger.map(r=>r[0]).filter(m=>(!allBases||packed.every(x=>!(x&m)))&&(maxDepth===Infinity||entry(m)<=maxDepth));
 const ix=new Map(rows.map((m,i)=>[m.toString(36),i]));
 const n=rows.length,P=Int32Array.from({length:n},(_,i)=>i),Z=new Int32Array(n).fill(1);
 const rt=i=>{while(P[i]!==i){P[i]=P[P[i]];i=P[i];}return i;};const merge=(x,y)=>{x=rt(x);y=rt(y);if(x===y)return;if(Z[x]<Z[y])[x,y]=[y,x];P[y]=x;Z[x]+=Z[y];};
 const Q=new Map();
 for(let i=0;i<n;i++){const m=rows[i];for(let r=m;r;r&=r-1n){const s=(m^(r&-r)).toString(36);const j=ix.get(s);if(j!==undefined)merge(i,j);const k=Q.get(s);if(k===undefined)Q.set(s,i);else merge(i,k);}}
 const C={};for(const m of peak){const i=ix.get(m.toString(36));if(i===undefined)continue;const root=rt(i);C[root]=(C[root]||0)+1;}
 return {n,keys:Q.size,peakComponents:Object.values(C).sort((a,b)=>a-b)};
};
return {trace,seq:[group(Infinity,false),group(Infinity,true),group(16,true)]};
})());
```
