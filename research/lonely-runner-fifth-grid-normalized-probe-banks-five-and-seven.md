# Five named fifth-grid times suffice, or seven with one erasure

The [five-grid clearance](https://github.com/eliottcassidy2000/math/blob/a081152a4cd39bccf72b1c2adfebc856b95f69a5/research/lonely-runner-nine-mover-five-dyadic-grid-clearance.md) checks all 128 sign-reduced odd numerators over 512 after the first four grids fail. In its specified nine-mover family, use the same normalization by odd dilation of the **speed residues**. On the six normalized seeds, only **five** fixed numerators are necessary and sufficient. If one candidate numerator may be unavailable, exactly **seven** are needed. Each bank is fixed on the normalized board; if the normalized speeds are d times the original speeds modulo 512, a normalized numerator a gives original numerator da modulo 512. This does not give five fixed absolute times for unnormalized tuples.

The optimal banks have a simple description. Set
```
K = {59, 69, 187, 197}
H = {41, 87, 169, 215}
```
All 24 minimum ordinary banks choose any three from K and any two from H. All four minimum one-erasure banks choose all of K and any three from H. Each entry is divided by 512. For example, {41,59,69,87,187}/512 is an optimal ordinary bank. The redundant bank is a geometric two-witness guarantee, not a general noisy communication protocol.

## Certificate

Keep one attainable 128-bit lonely-time mask per coherent lift. There are 190,144 distinct masks among the 196,608 choices. A bank must hit each mask at least r times, for r=1 or 2. This is a fixed *physical* probe problem, complementary to the [adaptive four-coset measurements](https://github.com/eliottcassidy2000/math/blob/b14a5298c6064b0ed5106bb61d9cbcb84e436f8a/research/lonely-runner-four-coset-seam-adaptive-four-probes.md): here the measured condition is safety at a named time, and success needs a witness rather than reconstructing a full signature.

A node records the chosen bank U and the remaining budget d. For an unsatisfied row B of deficit e, every completion chooses some e-element subset of B minus U. Branch on all such subsets. If the residual sets for some unsatisfied rows are mutually disjoint, the sum of their deficits is a valid lower bound. Stop when either the lower bound exceeds d or all rows are satisfied. Memoization by U alone is sound at a fixed starting budget because d is always that budget minus |U|. The full replay excludes budgets 4 and 6 and proves the bank classification by cardinality and the displayed form. It checks 722/3654 distinct nodes for r=1 and 181/1230 for r=2, at budgets 4/5 and 6/7 respectively. No claim is made outside the normalized family.

## Standalone replay

```js
const base=[1,11,15,27,28,29,44,46,51,52,55,57];
const mod=(v,m)=>((v%m)+m)%m;
const canonical=(v,m)=>Math.min(mod(v,m),mod(-v,m));
const inv=(a,m)=>{for(let i=1;i<m;i+=2)if(a*i%m===1)return i;throw Error("inv");};
function safe(V,a,m){return V.every(v=>16*canonical(v*a,m)>=m);}
function seed(){
 const W=[];
 for(let mask=0;mask<4096;mask++){
  const V=base.map((v,i)=>v+128*(mask>>i&1)),H=new Set();
  for(let a=1;a<128;a+=2)if(safe(V,a,256))H.add(canonical(a,32));
  if(H.size===3)W.push([...V,...[...H].map(a=>8*inv(a,32))].map(v=>canonical(v,256)));
 }
 return W;
}
function step(B,m){
 const words=m/128,A=Array.from({length:m/2},(_,i)=>i*2+1).slice(0,m/4);
 const M=Array.from({length:m},(_,v)=>{
   const b=new Uint32Array(words);A.forEach((a,j)=>{if(16*canonical(v*a,m)<m)b[j>>5]|=1<<(j&31);});return b;
 });
 const pool=new Set();const L=[],H=Array(m/4+1).fill(0), details=[];
 for(const V of B){
   let mn=m/4,ct=0;
   for(let mask=0;mask<32768;mask++){
     const b=new Uint32Array(words);
     for(let i=0;i<15;i++){const t=M[V[i]+(m/2)*(mask>>i&1)];for(let k=0;k<words;k++)b[k]|=t[k];}
     let n=0;for(let v of b)for(let x=(~v)>>>0;x;x=(x&(x-1))>>>0)n++;
     pool.add([...b].map(v=>(~v)>>>0).join(','));mn=Math.min(mn,n);H[n]++;
     if(!n){ct++;L.push(V.map((v,i)=>canonical(v+(m/2)*(mask>>i&1),m)));}
   }
   details.push([mn,ct]);
 }
 return {pool:[...pool],L,details,hist:H.map((n,i)=>[i,n]).filter(x=>x[1])};
}
function solve(pool,required,max){
 const pop=n=>{n>>>=0;let a=0;while(n){n=(n&(n-1))>>>0;a++;}return a;};
 const A=pool.map(str=>{const W=str.split(",").map(Number);let v=0n;for(let i=0;i<4;i++)v|=BigInt(W[i])<<BigInt(i*32);return {v,w:W,n:W.reduce((p,n)=>p+pop(n),0)};}).sort((a,b)=>a.n-b.n);
 const seen=new Set(), winners=new Set();let nodes=0;
 const cnt=n=>{let a=0;while(n){n&=n-1n;a++;}return a;};
 function walk(U,d){
   if(seen.has(U))return;seen.add(U);nodes++;
   let B=null,def=0,available=0,P=0n,pbound=0;
   for(const {v,w,n} of A){
     const pc=required===1?((v&U)?1:0):Math.min(required,cnt(v&U));
     const e=required-pc;
     if(!e)continue;
     if(d<e)return;
     const q=n-pc;
     if(B===null||q<available){B=v&~U;def=e;available=q;}
     if(required===1)break;
     const R=v&~U;if(!(R&P)){P|=R;pbound+=e;if(pbound>d)return;}
     if(pbound>=d&&B!==null)break;
   }
   if(B===null){winners.add(U);return;}
   function pick(R,V,k){
     if(!k){walk(U|V,d-def);return;}
     while(R){const b=R&-R;R^=b;pick(R,V|b,k-1);}
   }
   pick(B,0n,def);
 }
 walk(0n,max);
 const list=[...winners].map(v=>Array.from({length:128},(_,i)=>i).filter(i=>v>>BigInt(i)&1n).map(i=>2*i+1));
 return {nodes,count:list.length,list};
}
const B=seed(), data=step(B,512);
if(B.length!==6||data.pool.length!==190144)throw Error("physical lifts");
const K=[59,69,187,197], H=[41,87,169,215], J=[...K,...H], c=(a,b)=>a.filter(x=>b.includes(x)).length;
for(const [r,k,num] of [[1,4,0],[1,5,24],[2,6,0],[2,7,4]]){
 const o=solve(data.pool,r,k);
 if(o.count!==num)throw Error("minimax");
 if(o.list.some(A=>A.length!==k||c(A,J)!==k||c(A,K)!==(r===1?3:4)||c(A,H)!==(r===1?2:3)))throw Error("bank structure");
 console.log(r,k,o.nodes,o.count);
}

```
