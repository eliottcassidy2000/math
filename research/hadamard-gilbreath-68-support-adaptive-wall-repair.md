# Receipt-aware recovery of the 14-gap support needs at most five noisy reads

In the [fixed-panel result](https://github.com/eliottcassidy2000/math/blob/2c91fee4ec7afedeaa6e6c4000ae542319900ad4/research/cauchy-gilbreath-68-fourteen-support-exact-wall-repair.md), the bank must work regardless of the received span, CRT phase and clipped integer row. Let us see that receipt first, then adapt queries. Each query still asks whether a single original gap equals 14. The exact worst-case side-query counts over the 3,904 admissible words are:

|Depth|Truthful replies|At most one false reply, with rereads|
|---:|---:|---:|
|0|0|0|
|1–2|1|3|
|3–67|2|5|

At depth 67 every one of the ten receipts needs 2/5, even the two receipts with only three possible supports. The six-index fixed bank and eighteen-read fixed noisy budget are therefore answering a different question.

The replay groups admissible words by the actual integer row, span and phase, discarding duplicate supports inside a receipt. After any query the original supports partition into candidates A compatible without a lie and B compatible with one already spent. For answer yes to support subset S, the new sets are A intersect S and (B intersect S) union (A minus S); answer no swaps S with its complement. Ignoring the newly false transition gives the truthful case. Each read may use any original coordinate, and recursion on the remaining depth gives both the upper and lower bounds. Constant queries are unnecessary: a truthful answer to one provides no new information and wastes a read in the worst case. Repeated queries are allowed and complementary columns are identical up to reversing the yes/no convention. This is a finite support result, not a prime-adjacency claim.

```js
const census=(N)=>{

function lift(BASE,extra,lower){
const M=BASE.reduce((a,b)=>a*b,1),A=new Uint8Array(M);A.fill(1);for(const p of BASE)for(let i=0;i<M;i+=p)A[i]=0;
let last=0,cut;
for(let x=1;x<M;x++)if(A[x]){if(last&&x-last>14){cut=x;break}last=x}
if(!cut)throw Error("missing cut");
const G=[2,6,10,14], log=[],nr=extra.length;let best=lower-1,wit=null,W=new Map;
function go(v,k){
 if(v.length<=best)return;log[k]=(log[k]||0)+1;
 let d=new Uint16Array(v.length), goTo=new Int32Array(v.length).fill(-1), besthere=0, st=-1, I=new Map(v.map((x,i)=>[x,i]));
 for(let i=v.length-1;i>=0;i--){for(let g of G){const j=I.get(v[i]+g);if(j!==undefined&&1+d[j]>d[i]){d[i]=1+d[j];goTo[i]=j;}}
  if(d[i]>besthere){besthere=d[i];st=i}}
 if(besthere<=best)return;
 if(k===nr){function read(i,demand,w){
  if(!demand){W.set(w.map((x,i)=>i?x-w[i-1]:0).slice(1).join(),w);return;}
  for(let g of G){const j=I.get(v[i]+g);if(j!==undefined&&d[j]>=demand-1)read(j,demand-1,w.concat(v[j]));}}
 for(let i=0;i<v.length;i++)if(d[i]>=lower)read(i,lower,[v[i]]);
 return;}
 const p=extra[k];for(let r=0;r<p;r++)go(v.filter(x=>x%p!==r),k+1);
}
let comp=[];
for(let y=cut;y<M+cut;y++)if(A[y%M]){
 if(comp.length&&y-comp.at(-1)>14){go(comp,0);comp=[];}
 comp.push(y);}
go(comp,0);
return [...W.values()];}
const P=[2,3,5,7,11,13,17,19,23], Q=[29,31,37,41,43,47,53,59,61,67];

const W=lift(P.slice(0,7),P.slice(7),N), B={},hist={};let admiss=0;
for(let w of W)if(Q.every(p=>new Set(w.map(x=>x%p)).size<p)){
 admiss++;w=w.map((x,i)=>x-w[0]);let R=[0],M=1,counts=[];
 for(let p of P){let S=new Set(w.map(x=>x%p));let good=Array.from({length:p},(_,i)=>i).filter(x=>!S.has((p-x)%p));counts.push(good.length);R=R.flatMap(a=>good.map(g=>{let y=a;while(y%p!==g)y+=M;return y;}));M*=p;}
 hist[counts.join()]=(hist[counts.join()]||0)+1;
 for(let a of R)(B[a]??=[]).push(w);
}
return {B,raw:W.length,admiss,hist};

};
let W=Object.entries(census(68).B).flatMap(([a,w])=>w.map(v=>{let row=v.slice(1).map((x,i)=>x-v[i]);return {k:a+"|"+v.at(-1),row,mask:row.reduce((s,x,i)=>s|(x===14?1n<<BigInt(i):0n),0n)};}));
const checks=((W)=>{

const nbits=x=>{let p=0;while(x){p++;x&=x-1;}return p;};
function opt(V,e){let n=V.length;if(n<=1)return 0;const full=(1<<n)-1,cols=new Set();
for(let i=0;i<68;i++){let m=0;for(let j=0;j<n;j++)if(V[j]>>BigInt(i)&1n)m|=1<<j;
 if(m&&m!==full)cols.add(Math.min(m,m^full));}
const cache=new Map();
function ok(A,B,t){
 if(nbits(A|B)<=1)return true;if(t===0)return false;
 const k=A+","+(B)+","+t;if(cache.has(k))return cache.get(k);
 for(let m of cols){let b=B&m,c=B&(full^m);
 if(e){b|=A&(full^m);c|=A&m;}
 if(ok(A&m,b,t-1)&&ok(A&(full^m),c,t-1)){cache.set(k,true);return true;}}
 cache.set(k,false);return false;
}
for(let i=0;i<=9;i++)if(ok(full,0,i))return i;throw Error("unresolved");
}
let out=[], keycache=new Map();
for(let d=0;d<68;d++){let G=new Map();for(let {k,row,mask} of W){let a=k+"|"+row.join();if(!G.has(a))G.set(a,new Set());G.get(a).add(mask);}
let mx=[0,0],hist={};for(let m of G.values()){let a=[...m].sort((a,b)=>a<b?-1:1),key=a.join();let s=keycache.get(key);if(!s){s=[opt(a,0),opt(a,1)];keycache.set(key,s);}let t=s.join();hist[t]=(hist[t]||0)+1;for(let j=0;j<2;j++)mx[j]=Math.max(mx[j],s[j]);}
out.push({d,mx,hist});for(let w of W)w.row=w.row.slice(1).map((x,i)=>Math.abs(x-w.row[i]));}
return out;

})(W);
if(checks.some(({d,mx})=>mx.join()!==(d===0?"0,0":d<=2?"1,3":"2,5"))||
   JSON.stringify(checks[67].hist)!=='{"2,5":10}')throw Error("adaptive budget");
```
