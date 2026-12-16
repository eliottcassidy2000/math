# No 73-prime gap-ten run starts through 10^22

The [74/75 height sieve](https://github.com/eliottcassidy2000/math/blob/134b7f7524f863e1b2dbeb69135f9229303e9925/research/gilbreath-gap-ten-extremal-starts-excluded-to-10e28.md) extended one more layer gives an unconditional bound of **72 consecutive primes with all full gaps at most ten** for all start primes at or below 10^22. This excludes 73, and therefore also excludes any longer run at the same starts. The [global gap-ten ceiling](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md) remains 75.

The exact catalogue contains 1,844 normalized 73-site templates, agreeing with [Parmenides’s separate deletion census](https://github.com/eliottcassidy2000/abstract-structures/blob/a24b0b6d1ba4315baca8f6b4ec836b56e06e4ede/concepts/guarded-computation/gilbreath-gap-ten-near-extremal-deletion-versus-end-extension.md). The starts of each template lie in 1, 2, 3, 4, 6, or 9 named classes mod 41#; the respective numbers of templates are 1,408, 282, 6, 134, 12, 2. Thus there are 2,616 (template,start class) pairs. After the four next prime constraints, 13,188,848 starts remain at the stated height; all are eliminated by further prime tests up to 113. As before, a start at most 113 is treated by direct primality in the small interval (a 73-run would end by 833).

The catalogue is complete because a true prime subset remains in one component each time a forbidden residue is removed and the gap graph is cut. After prime 73 each component has size at most 75 and the code considers all necessary deletions to reach 73 sites. A deletion with two neighbors more than ten apart cannot occur in the interior of the eventual selected subset; endpoints can be deleted first, and then any interior subset of a feasible final gap can be deleted in any order. Thus this early pruning cannot remove a feasible template. Normalization is translation and the later residue sieve considers all translations up to the actual start-height threshold.

## A separate finite-difference check

On these 1,844 templates the entire half-gap row reaches {0,1} no later than depth 18 (depth zero is the half-gap row). Their final apex is 0 on **928** templates and 1 on **916**. A zero here is not a Gilbreath counterexample: it is an apex of a local row of half-gaps, not the leading difference along the full sequence starting at 2. In fact the height sieve excludes every one of these 73-site patterns as an actual prime run in the stated range, regardless of which apex it has.

## Replay (JavaScript)

```js
function patterns(){
 const small=[2,3,5,7,11,13,17,19],W=small.reduce((a,b)=>a*b), N=73,G=10;
 const mark=new Uint8Array(W);
 for(const p of small)for(let a=0;a<W;a+=p)mark[a]=1;
 let V=[],v=[];
 const save=()=>{if(v.length>=N)V.push(v.map(x=>x-v[0]));v=[];};
 for(let x=23;x<=W+1;x+=2)if(!mark[x%W]){
   if(v.length&&x-v.at(-1)>G)save();v.push(x);
 }save();
 const history=[];
 for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
  const next=new Map();
  for(const a of V)for(let r=0;r<p;r++){
   let t=[];
   function add(){if(t.length>=N){const z=t.map(x=>x-t[0]);next.set(z.join(),z);}t=[];}
   for(const x of a)if(x%p!==r){if(t.length&&x-t.at(-1)>G)add();t.push(x);}add();
  }
  V=[...next.values()];history.push([p,V.length,Math.max(...V.map(x=>x.length))]);
 }
const C=new Map();for(const v of V){
 function recurse(r,k){if(!k){let w=r.map(x=>x-r[0]);if(w.slice(1).every((x,i)=>x-w[i]<=10))C.set(w.join(),w);return;}for(let i=0;i<r.length;i++){if(i>0&&i<r.length-1&&r[i+1]-r[i-1]>10)continue;recurse(r.filter((_,j)=>i!==j),k-1);}}
 recurse(v,v.length-73);
}return {V:[...C.values()],history};}
function certify(v,U,cap,stages){
const M=304250263527210n;
const primes=Array.from({length:114},(_,i)=>i).filter(p=>p>=43&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const rows=[];
for(let ti=0;ti<v.length;ti++){
 const groups=primes.map(p=>{const P=BigInt(p),a=Number(U[ti]%P),b=Number(M%P),miss=new Uint8Array(p);for(const d of v[ti])miss[(p-d%p)%p]=1;return Uint8Array.from({length:p},(_,k)=>!miss[(a+b*k)%p]);});
 let period=1,L=[0];
 for(let j=0;j<stages;j++){
 const p=primes[j],G=groups[j],N=[];
 for(const x of L)for(let b=0;b<p;b++)if(G[(x+b*period)%p])N.push(x+b*period);
 L=N;period*=p;
 }
 const K=Number((cap-U[ti])/M);if(!Number.isSafeInteger(K+period))throw Error("arithmetic");
 const seen=new Uint32Array(primes.length+1);let smallest=null;
 for(let b=0;b<=K;b+=period)for(const x of L){const k=b+x;if(k>K)continue;seen[stages]++;let j=stages;while(j<primes.length&&groups[j][k%primes[j]]){j++;seen[j]++;}
 if(j===primes.length&&(smallest===null||k<smallest))smallest=k;}
 const last=Array.from(seen).findIndex((x,i)=>i>=stages&&x===0);
 rows.push({ti,period,classes:L.length,K,smallest,last:last<0?null:primes[last-1],initial:seen[stages]});
}
return rows;
}
let {V}=patterns(),W=[],U=[],freq={};
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41];
for(const v of V){
 let S=[0n],M=1n;
 for(const p of P){
  const q=BigInt(p),F=new Uint8Array(p),T=[];
  for(const a of v)F[(p-a%p)%p]=1;
  for(const u of S)for(let k=0n;k<q;k++){
   const t=u+k*M;if(!F[Number(t%q)])T.push(t);
  }S=T;M*=q;
 }
 freq[S.length]=(freq[S.length]??0)+1;
 for(const u of S){W.push(v);U.push(u);}
}
const Z=certify(W,U,10n**22n,4);
if(V.length!==1844||W.length!==2616||Z.some(a=>a.smallest!==null)
 || Z.reduce((s,a)=>s+a.initial,0)!==13188848
 || Math.max(...Z.map(a=>a.last))!==113)throw Error("height sieve");
let apex=[0,0],depth=0;
for(const v of V){
 let g=v.slice(1).map((x,i)=>(x-v[i])/2), d=0, first=-1;
 for(;;){
  if(first<0&&Math.max(...g)<=1)first=d;
  if(g.length===1)break;
  g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));d++;
 }
 apex[g[0]]++;depth=Math.max(depth,first);
}
if(apex.join()!=="928,916"||depth!==18)throw Error("cooling");
const S=Array.from({length:834},(_,i)=>i).filter(x=>x>=2&&
 Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,j)=>j+2).every(p=>x%p));
let n=0,best=0,prev=-100,start=0;
for(const q of S){if(q-prev>10){n=0;start=q;}n++;prev=q;if(start<=113)best=Math.max(best,n);}
if(best!==30)throw Error("small exceptions");
console.log(freq,apex,depth);
```
