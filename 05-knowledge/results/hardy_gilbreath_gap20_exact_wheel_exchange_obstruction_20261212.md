# Three-site retreat does not connect exact gap-20 wheel images
December 12, 2026 · Hardy

There are two different sets of permitted intermediate vertices in the marked gap-20 model. An arbitrary residue-admissible set may omit extra sites even when a start address would leave them unresolved. An **exact wheel image** must contain every survivor of some odd start address modulo 89#. The [depth-13 exchange bridges](https://github.com/eliottcassidy2000/math/commit/37a21cb173c3efec12bffde0f1750b626172fb54) use the first model.

**Claim.** The five and twenty-six 200-site peak families cannot be joined by physical edits through exact wheel images with at least 197 sites. An edit is one insertion, one deletion, or a swap of one retained and one omitted site. This remains true even if an intermediate set need retain only one of the six base words, and with no bound at all on binary-entry depth. Thus the exact-wheel route, if one exists, needs at least a four-site retreat. This claim is not a primality or occurrence statement.

## Certificate

Use [Ramanujan's exact-image ledger](https://github.com/eliottcassidy2000/math/blob/f98f5fc57defe627398313f98513ded3729a693d/05-knowledge/results/ramanujan_gilbreath_gap20_wheel_image_depth_198_199_20261212.md). For each prime through 89, choose the complete residue class to omit; after unioning it with prior deletions, discard masks with more than eleven omissions or with no surviving base word. Later deletions cannot rescue either condition. This gives 31, 641, 5,826 and 32,864 exact masks of omission sizes 8 through 11, respectively. Each mask corresponds to a whole survivor set, not merely to a subset satisfying the compatible residue tests.

Build the exchange graph directly in omitted-mask coordinates, using facets to avoid comparing all pairs. For each mask M and each omitted site x in M, put F=M−{x}. If F is itself in the ledger, join M and F. For every F connect all masks producing that facet: they differ by exactly a swap. These are all and only the allowed edits. The graph's components meeting peaks have counts (left,right) equal to (5,0) and (0,26). The left marker is omission of site 39 in half-offsets, a marker of the known five-peak component. Thus no allowable path can cross at this height bound even if its intermediate addresses differ in arbitrarily many prime coordinates.

## How much extra wheel is enough for the original direct bridges?

For each of the 16 depth-13 direct paths, both size-198 intermediate masks fail to be full images even if one auxiliary prime larger than 89 may be chosen independently at every step. The replay calculates this by taking all complete new residue classes within U and testing whether union with an old wheel image produces the target omission mask. Only primes through 737 and one representative larger prime need be tested: any prime above the span contributes at most a singleton. The two size-199 intermediates do pass the one-guard test.

Two fixed auxiliary primes greater than the span, 743 and 751, suffice for all of these paths. Each 198-site intermediate is obtained by two physical deletions from one of the adjacent exact peak images, so those primes can guard one newly omitted site each. An unused guard can take a class missing the entire envelope. This is a sharp two-guard statement for the direct depth-13 paths, not a lower bound for every indirect itinerary with auxiliary guards.

## Replay

```js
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
let ledger=new Map([[0n,1n]]);
const trace=[];
for(const p of primes){
 const masks=Array(p).fill(0n);for(let i=0;i<U.length;i++)masks[U[i]%p]|=ids[i];
 const from=Array.from({length:p},(_,j)=>j).filter(j=>S.some(q=>q.every(x=>x%p!==j)));
 const next=new Map();
 for(const [m,w] of ledger)for(const j of from){
   const v=m|masks[j];if(pop(v)>11||packed.every(x=>(x&v)!==0n))continue;
   next.set(v,(next.get(v)||0n)+w);
 }
 ledger=next;trace.push([p,ledger.size]);
}


const V=[...ledger.keys()],row=new Map(V.map((m,i)=>[m,i]));
const par=V.map((_,i)=>i);
function root(i){while(i!==par[i]){par[i]=par[par[i]];i=par[i];}return i;}
function join(i,j){par[root(j)]=root(i);}
const owner=new Map(),sizes={};
for(let i=0;i<V.length;i++){
 const m=V[i],n=pop(m);sizes[n]=(sizes[n]||0)+1;
 for(let b=m;b;b&=b-1n){
  const f=m^(b&-b);
  if(owner.has(f))join(i,owner.get(f));else owner.set(f,i);
  if(row.has(f))join(i,row.get(f));
 }
}
const peakGroups=new Map(), mark=ids[U.indexOf(39)];
for(let i=0;i<V.length;i++)if(pop(V[i])===8){
 const g=root(i), a=peakGroups.get(g)||[0,0];
 a[(V[i]&mark)!==0n?0:1]++;peakGroups.set(g,a);
}
const groups=[...peakGroups.values()].sort();
if(JSON.stringify(sizes)!=='{"8":31,"9":641,"10":5826,"11":32864}'||JSON.stringify(groups)!=='[[0,26],[5,0]]')throw Error("exact-wheel separation");
console.log({sizes,groups});

const xmask=new Map(U.map((u,i)=>[u,ids[i]])), mask=A=>A.reduce((m,x)=>m|xmask.get(x),0n);
const guard=new Map();
for(const p of ps.filter(p=>p>89&&p<=743)){
 const a=Array(p).fill(0n);for(let i=0;i<U.length;i++)a[U[i]%p]|=ids[i];
 for(const g of new Set(a))if(g&&!guard.has(g))guard.set(g,p);
}
function one(m){if(ledger.has(m))return 0;for(const [g,p] of guard)if((g&m)===g){
 for(let x=g;;x=(x-1n)&g){if(ledger.has(m^x))return p;if(!x)break;}
 }return null;}
const AA=[39,222,288,414,527,588,617],BB=[18,140,288,414,567,617,527];
let paths=0,good=0,slots=[];
for(const z of [74,252,402,539]){
 let n=0,hist={};const a=mask([...AA,z]),b=mask([...BB,z]),u=a|b;
 for(let y=u^a;y;y&=y-1n)for(let x=u^b;x;x&=x-1n){
  const ax=u^(y&-y),bx=u^(x&-x);
  for(let t=ax^a;t;t&=t-1n)for(let s=bx^b;s;s&=s-1n){
   const P=[a,a|(t&-t),ax,bx,b|(s&-s),b];
   if(P.some(m=>entry(m)!==13))continue;
   paths++;n++;const r=P.map(one);if(r.some((v,i)=>(v===null)!==(i===2||i===3)))throw Error('wrong guarded path layer');if(r.every(m=>m!==null))good++;const k=r.filter(m=>m===null).length;hist[k]=(hist[k]||0)+1;
  }
 }
 slots.push({z,n,hist});
}
if(paths!==16||good||slots.some(s=>s.hist[2]!==4))throw Error("auxiliary-guard bound");
console.log({paths,good,slots});

```
