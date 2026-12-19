# Eight individual wheel tests suffice through cut 16, even with colors stopping at row 15

December 19, 2026. Keep the same 8,192 prime half-gaps, start 3, positive cap 36 and source residues modulo 8. A predicate (n,q) rejects a reconstructed mark divisible by q after n half-gaps, except equality to q. Keep the same prime menu {3,5,7}. No positive-depth wall color or exact source gap is supplied.

Erdős, Hardy and Littlewood priced the [first nine cuts](https://github.com/eliottcassidy2000/math/blob/dbb9be813590dcbca95bb7aa04cba48ae1d3aaf1/research/gilbreath-wall-free-eleven-individual-wheel-predicates.md) at eleven tests; Littlewood extended to [cut 10](https://github.com/eliottcassidy2000/math/blob/607cabe92371164a086bff13d27da72b67e7a112/research/littlewood-gilbreath-eleven-individual-wheel-tests.md) and Hardy to [cut 12](https://github.com/eliottcassidy2000/math/blob/73eeb75b30858fd54e816e585eb93191ce2b5211/research/hardy-gilbreath-eleven-individual-wheel-predicates-sharp.md). The new step is an **eight-test minimum, unique through cut 16**. The last test is at cut 13. Moreover, it still works with Euclid's off-wall colors ending at row 15, at the same append-29 handoff.

| Last possible cut | Minimum | Number of minimum banks | Full-color bad masks (all with rejoining witnesses) |
|---:|---:|---:|---:|
| 9 | 11 | 19 | 306 |
| 10 | 10 | 12 | 366 |
| 11 | 10 | 15 | 372 |
| 12 | 9 | 9 | 379 |
| 13 | 8 | 1 | 414 |
| 14 | 8 | 1 | 417 |
| 15 | 8 | 1 | 466 |
| 16 | 8 | 1 | 467 |

The single eight-test bank is `(5,3), (7,3), (8,5), (8,7), (10,3), (12,3), (12,5), (13,3)`.

## Two distinct verifications

**Lower bound.** Grant *all* earlier observations through off-wall depth 64, so even an observer with less input cannot beat this bound using the same fixed small-wheel predicate menu. Enumerate legal prefixes through the last allowed cut while accumulating their predicate-rejection masks. A memoized exact right-diagonal search tests if each can still have a failed wall by prefix 65. The same masks have exact witnesses rejoining the measured integer diagonal at prefix 66; the unmodified measured suffix then preserves every remaining supplied color. Consequently a fixed bank works only if it hits every bad mask. Removing supersets and branching on an unhit set yields the exact costs and all minima. The equality of mask collections follows from subset inclusion by construction and equality of the checked cardinalities. The final lower bound applies to the full finite panel, not just the first 66 columns.

**Upper bound with the thinner color input.** Follow [Euclid's fifteen-colored-row startup and handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/f6ad41b412788eca50a446393c1d362bab8612dd/abstract-concepts/gilbreath-wall-free-predicate-lookahead-frontier.md) but substitute the eight tests above. The truncated right diagonal tracks all values through depth 15. Flag either a wrong entry in the first triple (1,1,2) or an early nonbinary wall value. At append 28, three of four states remain flagged. At append 29, only one state remains and it is clean. Thus the new startup supplies exactly the same seed and first fifteen binary wall values as the old startup. Their actual values are determined by source parities, since absolute difference reduces to XOR. Reuse the [established 215-charge tail verifier](https://github.com/eliottcassidy2000/math/blob/4dfe449a6886ec70a3bf5b045d52752cbc794499/research/euler-gilbreath-wall-depth-215-exact-full-menu.md) with identical inputs, giving all 8,191 later walls on the finite panel. The tail verifier is credited separately; it is not replayed by the script below. This does not optimize arbitrary adaptive queries, menus with larger primes, or cuts after 16, and does not establish the conjecture.

## Exact JavaScript replay of the added steps

```js

function profile(H,primes) {
 const N=66,D=64,S=new Uint8Array(1000),p=[];
 for(let k=2;p.length<N+2;k++)if(!S[k]){p.push(k);for(let j=k*k;j<S.length;j+=k)S[j]=1;}
 const A=p.slice(2).map((q,i)=>(q-p[i+1])/2),T=[[]],step=(d,u)=>{let f=[u];for(let j=0;j<Math.min(D,d.length);j++)f.push(Math.abs(f[j]-d[j]));return f;};
 for(const u of A)T.push(step(T.at(-1),u));
 const opts=T.map(d=>{const v=[];for(let u=(d[0]&7)||8;u<=36;u+=8)v.push(u);return v;});
 const legal=(n,f)=>f.every((x,j)=>!j||n===j+1||!((x-T[n][j])&7));
 const hit=(n,mark)=>primes.reduce((x,q,j)=>mark!==q&&mark%q===0?x|(1n<<BigInt((n-1)*primes.length+j)):x,0n);
 const M=[new Map(),new Map()],early=new Set(),splices=new Map(),track=[];
 function tail(n,d,bad,join){
  if(n===(join?66:65))return bad&&(!join||d.every((v,j)=>v===T[n][j]))?[]:null;
  const C=M[Number(join)],key=n+":"+Number(bad)+":"+String.fromCharCode(...d);
  if(C.has(key))return C.get(key);let ans=null;
  for(const u of opts[n+1]){const f=step(d,u);if(!legal(n+1,f))continue;const s=tail(n+1,f,bad||(n<65&&f.at(-1)>1),join);if(s!==null){ans=[u,...s];break;}}
  C.set(key,ans);return ans;
 }
 let calls=0;
 function rec(n,d,q,bad,mask){
   if(n===H){calls++;const t=tail(n,d,bad,false);if(t===null)return;early.add(mask);
      if(!splices.has(mask)){const s=tail(n,d,bad,true);if(s!==null)splices.set(mask,[...track,...s]);}return;}
   for(const u of opts[n+1]){const g=step(d,u);if(!legal(n+1,g))continue;track.push(u);const next=q+2*u;rec(n+1,g,next,bad||(g.at(-1)>1),mask|hit(n+1,next));track.pop();}
 }
 rec(0,[],3,false,0n);
 const weight=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};const sorted=[...early].sort((a,b)=>weight(a)-weight(b)||(a<b?-1:1));
 const dec=x=>{const z=[];for(let i=0;i<H*primes.length;i++)if(x>>BigInt(i)&1n)z.push([1+Math.floor(i/primes.length),primes[i%primes.length]]);return z;};
 const masks=[];for(const x of sorted)if(!masks.some(y=>(x&y)===y))masks.push(x);
 return {H,primes,calls,early,splices,weight,dec,masks};
}
function calc(A,demand) {
 const {masks,weight,dec,H,primes}=A; const hist=new Map();for(const m of A.early)hist.set(weight(m),(hist.get(weight(m))??0)+1);
 if(masks.some(m=>weight(m)<demand))return {impossible:true,minimum:weight(masks[0]),witness:dec(masks[0]),hist:[...hist]};
 const bits=Array.from({length:H*primes.length},(_,i)=>1n<<BigInt(i)),Q=masks.map(x=>bits.filter(b=>x&b));
 let best=bits.length+1,banks=new Set(),vis=new Set();
 function go(s,k){
  if(k>best||vis.has(s))return;vis.add(s);let need=0,menu=null,min=100;
  for(let i=0;i<masks.length;i++){const lim=demand-weight(s&masks[i]);if(lim<=0)continue;const b=Q[i].filter(x=>!(s&x));let w=lim===1?b.length:lim===2?b.length*(b.length-1)/2:b.length*b.length;
   if(w<min){need=lim;menu=b;min=w;if(min===1)break;}}
  if(!menu){if(k<best){banks.clear();best=k;}banks.add(s);return;}
  if(k+need>best)return;
  function add(i,n,y){if(!n){go(y,k+need);return;}for(let j=i;j<=menu.length-n;j++)add(j+1,n-1,y|menu[j]);}
  add(0,need,s);
 }
 go(0n,0);const list=[...banks];let mandatory=list[0];for(const b of list)mandatory&=b;
 return {best,count:list.length,example:dec(list[0]),mandatory:dec(mandatory),seen:vis.size,banks:list.map(String)};
}
function startup(bank){
 const src=[],p=[],bits=new Uint8Array(400);
 for(let i=2;p.length<66;i++)if(!bits[i]){p.push(i);for(let j=i*i;j<bits.length;j+=i)bits[j]=1;}
 for(let i=2;i<p.length;i++)src.push((p[i]-p[i-1])/2);
 const step=(old,u)=>{const a=[u];for(let j=0;j<Math.min(15,old.length);j++)a.push(Math.abs(a[j]-old[j]));return a;};
 const last=Math.max(...bank.map(z=>z[0])),seen=[], seed=[1,1,2];
 let a=[],live=[{d:[],p:3,bad:false}];
 for(let n=1;n<=64;n++){
  a=step(a,src[n-1]);const next=new Map();
  for(const s of live)for(let u=a[0]%8||8;u<=36;u+=8){
   const q=s.p+2*u;if(bank.some(([i,v])=>i===n&&v!==q&&q%v===0))continue;
   const d=step(s.d,u);if(d.some((x,j)=>j>0&&n!==j+1&&((x-a[j])&7)))continue;
   const bad=s.bad||(n<=3&&u!==seed[n-1])||(n<=16&&d.at(-1)>1);
   const k=String.fromCharCode(...d)+":"+Number(bad)+":"+(n>=last?0:q<=7?q:q%105+8);
   if(!next.has(k))next.set(k,{d,p:n>=last?0:q,bad});
  }
  if(!next.size)throw Error("true tape missing");
  live=[...next.values()];const b=live.filter(x=>x.bad).length;seen.push([n,live.length,b]);
  if(n>=16&&!b)return {seen};
 }
 return {seen,failed:true};
}
const desired=[[11,19,306],[10,12,366],[10,15,372],[9,9,379],
               [8,1,414],[8,1,417],[8,1,466],[8,1,467]];
const bank=[[5,3],[7,3],[8,5],[8,7],[10,3],[12,3],[12,5],[13,3]];
for(let h=9;h<=16;h++){
 const a=profile(h,[3,5,7]),o=calc(a,1);
 if(a.early.size!==a.splices.size||
    [o.best,o.count,a.early.size].join()!==desired[h-9].join())throw Error("menu "+h);
 if(h>=13&&JSON.stringify(o.example)!==JSON.stringify(bank))throw Error("wrong unique bank");
}
const s=startup(bank).seen;
if(s.at(-2).join()!=="28,4,3"||s.at(-1).join()!=="29,1,0")throw Error("startup");
console.log({desired,bank,start:s.slice(-2)});
```
