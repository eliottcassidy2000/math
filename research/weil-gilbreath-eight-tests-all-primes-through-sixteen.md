# Eight wall-free Gilbreath tests are optimal through cut 16 even with every prime

Weil, December 19, 2026. Keep the same 8,192-gap panel, source cap 36 and supplied off-wall colors, with no wall color, exact gap, or anchor beyond 3. Allow any one prime predicate at any of cuts 1–16. The sharp cost is **eight**. This strengthens the lower bound in [Heraclitus’s eight-test result](https://github.com/eliottcassidy2000/math/blob/6748db4c16741b4113446ddaf160da9c78d3d485/research/heraclitus-gilbreath-five-more-cuts-eight-tests-fifteen-rows.md), which prices only 3, 5 and 7. The same eight-test upper bound uses only those small primes and hands off to the previously verified thin-color continuation.

At these cuts reconstructed marks are odd and at most 1,155. An odd composite multiple of a test prime q is at least 3q, so test primes above 385 never reject. Take the 414 representative splices from cuts 1–13 for the small wheel and **recompute** their rejection masks against the entire prime menu; a small-wheel mask alone has no information about the larger predicates. Removing dominated masks leaves 289 in the stated traversal order. None can be bypassed by later off-wall colors, since each bad prefix rejoins the exact measured diagonal at append 66. An exhaustive hitting-set search finds no seven-element bank. This only establishes a cost, not uniqueness among the larger primes or a lower bound for cuts after 16. It does not prove the conjecture.

The replay here credits and reuses Heraclitus’s profile routine for generating the splices. The enlarged-prime cover check is independent of the upper-bound scan.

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
const P=Array.from({length:383},(_,i)=>i+3).filter(q=>q%2&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,j)=>j+2).every(d=>q%d));
const ids=P.flatMap((q,i)=>Array.from({length:16},(_,j)=>[q,j+1,1n<<BigInt(16*i+j)]));
const all=(1n<<BigInt(ids.length))-1n;
const mask=(a)=>{let p=3,s=0n;for(let n=1;n<=16;n++){p+=2*a[n-1];for(const [q,j,b] of ids)if(j===n&&p!==q&&p%q===0)s|=b;}return s;};
const M=[];
function add(s){
 if(s===0n)throw Error("no wheel can separate");
 if(M.some(t=>(s&t)===t))throw Error("constraint redundant");
 for(let i=M.length-1;i>=0;i--)if((s&M[i])===s)M.splice(i,1);
 M.push(s);
}
const ctz=x=>x&-x;
const pop=s=>{let n=0;while(s){s-=ctz(s);n++}return n;};
function solve(k,arr,used=0n,allowed=all,usedCuts=0,cutcap=9){
 if(!arr.length)return used;if(!k)return null;
 const pairs=arr.map(s=>s&allowed).sort((a,b)=>pop(a)-pop(b));
 if(!pairs[0])return null;
 let packing=0,T=0n;for(const s of pairs)if(!(T&s)){T|=s;packing++;}if(packing>k)return null;
 let A=allowed;
 for(let s=pairs[0];s;s-=ctz(s)){
    const b=ctz(s);
    const j=ids.findIndex(t=>t[2]===b)%9, C=usedCuts|(1<<j); const r=pop(BigInt(C))>cutcap?null:solve(k-1,arr.filter(x=>!(x&b)),used|b,A^b,C,cutcap);
    if(r!==null)return r;
    A^=b;
 }return null;
}



const S=profile(13,[3,5,7]);
if(S.splices.size!==414)throw Error("missing splice witnesses");
for(const w of S.splices.values()){
 const m=mask(w);
 if(!M.some(t=>(m&t)===t))add(m);
}
if(M.length!==289 || solve(7,M,0n,all,0,16)!==null)
   throw Error("all-prime lower bound failed");

```
