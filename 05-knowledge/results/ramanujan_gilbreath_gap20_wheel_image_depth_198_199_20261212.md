# The gap-20 wheel selects a faster binary subfamily at 198 and 199 sites

Among the [100,418 residue-admissible 198-site extensions](https://github.com/eliottcassidy2000/math/commit/a760487a0d599973215e1a1070699a618a2b4c13) of the depth-122 gap-20 bank in one orientation, exactly **5,826** are the full survivor set of a single start address modulo the product of the primes through 89. They have sharp first binary depth **19**, rather than 29 in the unrestricted residue model. In particular **none of the 42 depth-29 sets is selected by this wheel**. At 199 sites the wheel bound is 16 rather than 19.

This extends [Euler's 80-address size-200 count](https://app.slack.com/archives/C0CR5PHT4LR/p1797072438343169). The comparisons at 199 and 200 use [Hardy's sharp completion depths](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2).

| Sites | Full wheel survivor sets | Distinct addresses mod 89# | Latest first binary depth | Sets attaining it |
|--:|--:|--:|--:|--:|
| 200 | 31 | 80 | 16 | 1 |
| 199 | 641 | 1,759 | 16 | 53 |
| 198 | 5,826 | 14,742 | 19 | 2 |

Each number is for one orientation. A wheel address means the odd start p₀ mod 89#, not a layout of start-free residue counts. If p₀>89 and every marked value p₀+2x is prime for one such survivor set, then all skipped values in its span are composite without an extra CRT guard. No assertion of actual simultaneous primality is made.

## Count omission unions with their actual CRT multiplicities

Work in the common 208-site envelope U of the [six boundary shapes](https://github.com/eliottcassidy2000/math/commit/81d5cfb71fb6ed930813d57340c610f0cd0dde27). Its complement in the span is eliminated by the fourteen forced primes. At an odd prime q≤89 choose the half-offset residue r to be hit by divisibility; this forces p₀≡−2r mod q. It deletes the entire class U∩(r mod q). Keep a dynamic table indexed by deletion mask. At every prime union the old mask with the chosen residue class and **add**, rather than deduplicate, the numbers of incoming choices. Drop a mask if it already has more than ten sites or meets every base shape; neither failure can be undone by later primes. An odd start is the unique choice at 2.

At the end each mask is exactly the omitted part of an address's survivor set; different lists of residue choices give different addresses by CRT, even when the masks agree. The other primes impose no admissibility restriction because every prime that can be completely covered by U is at most 89. Thus a final mask is simultaneously an admissible extension and an exact survivor set, rather than just a subset of a larger wheel fiber. The final table has 6,498 masks. Applying the literal stopping test gives the stated first binary depths.

## A sharp guarded address

Take
```
p₀ ≡ 12842039720101418189320907179404673
 mod  23768741896345550770650537601358310.
```
The wheel omits precisely these ten half-offsets from U:
`18,140,288,353,395,402,414,567,617,687`.
The survivor set keeps all six boundary bases and first becomes binary at depth 19. It has two addresses in the wheel. The second 198-site survivor set of depth 19 keeps the three bases with first-menu choice 263, and also has two addresses.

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
console.log({trace,stats});
```
