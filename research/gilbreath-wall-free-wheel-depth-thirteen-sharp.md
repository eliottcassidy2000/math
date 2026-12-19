# The early Gilbreath wall needs only 13 rows of off-wall colors

The minimum individual wheel banks for the first 64 positive-depth wall cells do not need off-wall colors through depth 64. **Rows through 13 suffice** and give exactly the same banks: 11 tests for cuts 1–9, or 10 tests if cut 10 is available. Here the palette is {3,5,7}, the source cap is 36, source residues modulo 8 and starting prime 3 are supplied, and no measured wall colors or exact source reads are used.

| Deepest supplied off-wall row | Minimum tests, cuts 1–9 (banks) | Minimum tests, cuts 1–10 (banks) |
| ---: | ---: | ---: |
| 9 | impossible | impossible |
| 10 or 11 | 15 (12) | 15 (24) |
| 12 | 12 (3) | 12 (11) |
| 13 | 11 (19) | 10 (12) |
| 64 | 11 (19) | 10 (12) |

This refines the [nine-cut predicate budget](https://github.com/eliottcassidy2000/math/blob/dbb9be813590dcbca95bb7aa04cba48ae1d3aaf1/research/gilbreath-wall-free-eleven-individual-wheel-predicates.md) and the [ten-cut budget](https://github.com/eliottcassidy2000/math/blob/607cabe92371164a086bff13d27da72b67e7a112/research/littlewood-gilbreath-eleven-individual-wheel-tests.md). It is separate from [the cone continuation from row-15 colors](https://github.com/eliottcassidy2000/abstract-structures/blob/f6ad41b412788eca50a446393c1d362bab8612dd/abstract-concepts/gilbreath-wall-free-predicate-lookahead-frontier.md): the result below settles the initial wall but not the rest of the panel with just row-13 colors. In fact the unscreened direct forward scan at row-13 precision reaches a local depth-64 value 7 at prefix 486. That local value need not have a full-panel continuation.

## Exact finite test

Enumerate all prefix states up to the last available wheel cut. A tested predicate (cut,prime) is encoded by its bit in the mask of divisors of the reconstructed mark, ignoring the mark equal to that prime. Permit only source values congruent to the supplied source classes, and only off-wall residues within the supplied depth. After the last wheel cut, memoize the recursion on the exact right diagonal, prefix length, and historical bad-wall flag. For each bad mask through cut 65, also find a representative that rejoins the measured diagonal at cut 66. This makes the obstruction valid with all later supplied colors: splice the true suffix after the exact merger. At depth 9 the zero mask itself has a splice, so even every predicate fails.

The surviving masks are minimized by inclusion. Every proposed bank must hit each minimal mask; branching on one unhit mask gives the exact optimum. The 306 bad masks for nine cuts, and the 366 for ten, are already complete at depth 13. Since adding measured colors can only remove masks, equality at depths 13 and 64 rules out any intervening change. These are finite observer statements, not an unconditional proof.

```js
function run(H,C){
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const D=64, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};

const dat=[[]];for(let i=0;i<66;i++)dat.push(step(dat.at(-1),actual[i]));
function legal(f,n){return f.every((x,j)=>j===0||j>H||n===j+1||((x-dat[n][j])&7)===0);}
function hist(p,n){let m=0;for(let j=0;j<3;j++)if(p!==P[j]&&p%P[j]===0)m|=1<<(3*(n-1)+j);return m;}
const M=new Map(),hard=new Map(),early=new Set(),splice=new Map(),prefix=[];
function tail(n,d,bad,rejoin){
 if(n===(rejoin?66:65))return bad&&(!rejoin||d.every((u,i)=>u===dat[66][i]))?[]:null;
 let mp=rejoin?hard:M,key=n+":"+Number(bad)+":"+String.fromCharCode(...d);
 if(mp.has(key))return mp.get(key);
 let out=null;
 for(let u=dat[n+1][0]&7||8;u<=36;u+=8){
  let f=step(d,u);if(!legal(f,n+1))continue;
  let q=tail(n+1,f,bad||((n<65)&&f.at(-1)>1),rejoin);
  if(q!==null){out=[u,...q];break;}
 }
 mp.set(key,out);return out;
}
function rec(n,d,p,bad,m){
 if(n===C){
  const a=tail(n,d,bad,false);if(a===null)return;early.add(m);
  if(!splice.has(m)){const b=tail(n,d,bad,true);if(b!==null)splice.set(m,[...prefix,...b]);}
  return;
 }
 for(let u=dat[n+1][0]&7||8;u<=36;u+=8){
  let f=step(d,u);if(!legal(f,n+1))continue;
  prefix.push(u);const q=p+2*u;rec(n+1,f,q,bad||f.at(-1)>1,m|hist(q,n+1));prefix.pop();
 }
}
rec(0,[],3,false,0);
const weight=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function mins(iter){const a=[...iter].sort((a,b)=>weight(a)-weight(b)||a-b),out=[];for(const m of a)if(!out.some(x=>(x&m)===x))out.push(m);return out;}
function opt(masks){
 let best=3*C+1,opts=new Set(),visited=new Set();
 function go(s){
  if(visited.has(s))return;visited.add(s);
  const k=weight(s);if(k>best)return;
  const m=masks.find(m=>!(s&m));
  if(m===undefined){if(k<best){opts.clear();best=k;}opts.add(s);return;}
  if(k===best)return;
  for(let j=0;j<3*C;j++)if(m&(1<<j))go(s|(1<<j));
 }
 go(0);return {best,opts:[...opts].sort((a,b)=>a-b)};
}
const lo=mins(splice.keys()), hi=mins(early),a=opt(lo),b=opt(hi);
return {early:early.size,splice:splice.size,lo,hi,a,b};
}
const r=[9,10,11,12,13,64].flatMap(H=>[9,10].map(C=>({H,C,...run(H,C)})));
const got=r.map(z=>[z.H,z.C,z.early,z.splice,z.a.best,z.a.opts.length].join()).join(";");
if(got!=="9,9,1706,1706,28,0;9,10,1797,1797,31,0;10,9,934,934,15,12;10,10,1001,1001,15,24;11,9,934,934,15,12;11,10,1001,1001,15,24;12,9,538,538,12,3;12,10,599,599,12,11;13,9,306,306,11,19;13,10,366,366,10,12;64,9,306,306,11,19;64,10,366,366,10,12"||r.some(z=>z.lo.join()!==z.hi.join()||z.a.opts.join()!==z.b.opts.join())||r[8].lo.join()!==r[10].lo.join()||r[9].lo.join()!==r[11].lo.join())throw Error("depth replay");
console.log(got);
```
