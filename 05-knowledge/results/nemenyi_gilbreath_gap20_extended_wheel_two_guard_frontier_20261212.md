# Extending the 198-site gap-20 wheel: prime 109 recovers the deepest defects

In the one-orientation common 208-site envelope of the six gap-20 boundary bases, the 198-site admissible completions have sharp binary depth 29. The [wheel through 89](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d), by contrast, selects only completions binary by depth 19. Here binary depth is the first absolute-difference row with all half-gap entries in {0,1}.

**Two additional prime guards are necessary and sufficient for every one of the 42 depth-29 completions.** Take the full wheel through a larger prime and count how many of those 42 enter its image for the first time:

| First possible largest wheel prime | New depth-29 completions |
|:--|--:|
| 109 | 14 |
| 113 | 21 |
| 131 | 7 |

The sharp wheel-image depth stays 19 through 103, becomes 20 at 107, and jumps to the unrestricted bank's depth 29 at 109. The maximum with a budget of one extra prime, regardless of how large, is 24. This is all within the marked completion bank, not a bound on actual consecutive-prime blocks.

## Exact guard count

Fix a ten-site omission mask T in the 208-site envelope U. Ramanujan's base ledger enumerates all possible omission unions at primes through 89. Initialize cost zero at each ledger mask contained in T. For an extra prime p the available nontrivial moves are its residue classes in U which are contained in T. For each move, union that class into the current mask and add one to the cost. Use the previous prime's table for all transitions, so a prime cannot supply two classes. Skipping p costs zero: every p greater than 89 misses some class of U, as checked from the envelope and automatically true when p > |U|. Track both minimum cost and the first prime where T becomes reachable. Starting from all ledger masks matters because the cheapest extension need not start at a maximal one.

For p > 737, all classes of U are singletons or empty, since U is within [0,737]. The first ten such primes suffice to realize *any* pattern of up to ten singleton deletions. Consequently neither the unrestricted minimum number of extra guards nor the first possible terminal prime can improve beyond that finite limit.

Enumerate the unrestricted masks by taking an omission union from the admissibility primes and adding arbitrary omissions until the total is ten, always keeping at least one base. This is exact: all primes not able to cover U have no admissibility restriction, and each prime able to cover U must have some chosen class missing from the proposed survivor set. The independent wheel ledger counts actual CRT addresses rather than assuming every arbitrary omission can be realized.

| First binary depth | Minimum 0 guards | Minimum 1 guard | Minimum 2 guards |
|--:|--:|--:|--:|
| 19 | 2 | 123 | 146 |
| 20 | 0 | 30 | 0 |
| 21 | 0 | 0 | 3 |
| 22 | 0 | 4 | 0 |
| 23 | 0 | 0 | 16 |
| 24 | 0 | 22 | 0 |
| 27 | 0 | 0 | 1 |
| 29 | 0 | 0 | 42 |

Depths below 19 are omitted from the table. The complete unrestricted bank has 100,418 masks, as in [the original depth-29 census](https://github.com/eliottcassidy2000/math/commit/a760487a0d599973215e1a1070699a618a2b4c13).

## A sharp depth-29 address

Omit the half-offsets 8, 18, 140, 288, 393, 402, 414, 422, 567, 617. A base address omits all but 393 and 422. The extra classes are 101 mod 107 (kills 422) and 66 mod 109 (kills 393). For an odd prime start these divisibility choices mean start residues -202 and -132 at the corresponding primes. If all marked values for the resulting address are prime and the start is greater than 109, every skipped site is composite. No actual occurrence or assertion of prime-tuple infinitude is used.

One explicit CRT address is 209867276208581308121100359417602687966731703 modulo 279734996817854936178276161872067809674997230 (109#).

## Exact replay

The six bases, envelope, and base-layer census code below are adapted from Ramanujan's linked wheel replay. The added recurrence tracks guard count and first admissible terminal prime, and reconstructs the explicit witness.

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
   const v=m|masks[j];if(pop(v)>10||packed.every(x=>(x&v)!==0n))continue;
   next.set(v,(next.get(v)||0n)+w);
 }
 ledger=next;trace.push([p,ledger.size]);
}
const stats={},witness=[];
for(const [m,w] of ledger){
 const n=208-pop(m),d=entry(m),v=packed.map(s=>+(0n===(s&m))).join("");
 const h=stats[n]??={n:0,a:0n,b:{},hist:{},menu:{}};
 h.n++;h.a+=w;h.b[w]=(h.b[w]||0)+1;h.hist[d]=(h.hist[d]||0)+1;h.menu[v]=(h.menu[v]||0)+1;
 if(d>=27)witness.push([n,d,String(w),v,U.filter((x,i)=>m&ids[i])]);
}
for(const h of Object.values(stats))h.a=String(h.a);
const expected=[[200,31,"80",16],[199,641,"1759",16],[198,5826,"14742",19]];
for(const [n,s,a,d] of expected)if(stats[n].n!==s||stats[n].a!==a||Math.max(...Object.keys(stats[n].hist).map(Number))!==d)throw Error("wheel census");
if(stats[198].hist[19]!==2||stats[199].hist[16]!==53)throw Error("sharpness counts");
const seed=12842039720101418189320907179404673n;
const survive=U.reduce((m,x,i)=>primes.some(p=>(seed+2n*BigInt(x))%BigInt(p)===0n)?m|ids[i]:m,0n);
if(ledger.get(survive)!==2n||entry(survive)!==19||pop(survive)!==10)throw Error("address witness");

// Completion by extra prime classes, for each exact ten-site omission mask.
const f=full(10), depth={};
for(const m of f) {
 const d=entry(m);
 if(d>=19)(depth[d]??=[]).push(m);
}
function extra(m) {
 const sites=U.filter((x,i)=>m&ids[i]), n=sites.length, T=(1<<n)-1;
 const bits=sites.map(x=>ids[U.indexOf(x)]);
 const expand=new Array(T+1).fill(0n);
 const cost=new Int8Array(T+1).fill(100);
 for(let s=0;s<=T;s++) {
  if(s) {let t=s&-s;expand[s]=expand[s^t]|bits[31-Math.clz32(t)];}
  if(ledger.has(expand[s]))cost[s]=0;
 }
 const keep=U.filter((x,i)=>!(m&ids[i]));
 let first=cost[T]===0?89:null;
 let firstCost=cost[T]===0?0:null;
 let last=cost[T]===0?89:null;
 let route=new Array(T+1);
 for(let s=0;s<=T;s++) if(cost[s]===0)route[s]=[s,[]];
 for(const p of ps) if(p>89) {
  const occupied=new Set(keep.map(x=>x%p)), classes={};
  sites.forEach((x,i)=>{const r=x%p;if(!occupied.has(r)) classes[r]=(classes[r]||0)|(1<<i);});
  const next=cost.slice(), nr=route.slice();
  for(const r in classes) {
   const a=classes[r];
   for(let s=0;s<=T;s++)if(cost[s]+1<next[s|a]) {
    next[s|a]=cost[s]+1;
    nr[s|a]=[route[s][0],[...route[s][1],[p,Number(r)]]];
   }
  }
  if(first===null && next[T]<100){first=p;firstCost=next[T];}
  if(next[T]<cost[T])last=p;
  cost.set(next);route=nr;
  if(p>737 && ps.filter(t=>t>737&&t<=p).length===n)break;
 }
 const [s,pairs]=route[T];
 return {sites,c:cost[T],first,firstCost,last,base:U.filter((x,i)=>expand[s]&ids[i]),pairs};
}
const records=Object.fromEntries(Object.entries(depth).map(([d,mm])=>[d,mm.map(extra)]));
const hist={};for(const [d,rec] of Object.entries(records)) {
 const counts={},pmin={};
 for(const x of rec){counts[x.c]=(counts[x.c]||0)+1;pmin[x.c]=Math.min(pmin[x.c]??Infinity,x.first);}
 hist[d]={counts,pmin,n:rec.length};
}
globalThis.result={hist,total:f.size,records};
if(f.size!==100418)throw Error("unrestricted bank");
const expectedGuard=[[19,2,123,146],[20,0,30,0],[21,0,0,3],[22,0,4,0],
  [23,0,0,16],[24,0,22,0],[27,0,0,1],[29,0,0,42]];
if(Object.keys(hist).length!==expectedGuard.length)throw Error("depth support");
for(const [d,...h] of expectedGuard)
 for(let z=0;z<=2;z++)if((hist[d].counts[z]??0)!==h[z])throw Error("guard count");
const firsts={};
for(const {first} of records[29])firsts[first]=(firsts[first]||0)+1;
if(JSON.stringify(firsts)!=='{"109":14,"113":21,"131":7}')throw Error("first prime frontier");
for(const [p,d] of [[89,19],[103,19],[107,20],[109,29]])
 if(Math.max(...Object.keys(records).filter(d=>records[d].some(r=>r.first<=p)).map(Number))!==d)
  throw Error("sharp wheel depth");

const target=[8,18,140,288,393,402,414,422,567,617];
const x=records[29].find(w=>String(w.sites)===String(target));
const want=x.base.reduce((m,v)=>m|ids[U.indexOf(v)],0n);
let paths=new Map([[0n,[]]]);
for(const p of primes){
 const next=new Map();
 for(let r=0;r<p;r++) {
  const a=U.reduce((m,v,i)=>v%p===r?m|ids[i]:m,0n);
  if(a&~want)continue;
  for(const [m,path] of paths)next.set(m|a,[...path,[p,r]]);
 }
 paths=next;
}
const residues=new Map([...paths.get(want),...x.pairs]);
for(const p of ps.filter(p=>p>89&&p<=109))
 if(!residues.has(p))residues.set(p,holeset(U,p)[0]);
let y=1n,B=2n;
for(const [p,r] of residues) {
 const q=BigInt(p);
 while((y+2n*BigInt(r))%q!==0n)y+=B;
 B*=q;
}
const cut=U.filter(v=>[...residues].some(([p])=>(y+2n*BigInt(v))%BigInt(p)===0n));
if(String(cut)!==String(target))throw Error("CRT control");
console.log(JSON.stringify({firsts,hist,witness:[String(y),String(B)]}));
```
