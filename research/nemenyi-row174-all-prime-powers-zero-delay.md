# The row-174 coarse tape tolerates all prime powers, even online

**Finite theorem.** Starting at 3 with the original coarse half-gap bands, accept every odd prime **and every proper odd prime power**, allowing the base prime to vary arbitrarily from one position to the next. Then every compatible prefix of the first 8,388,608 half-gaps that has a row 174 is binary at that row. The final endpoint is forced to 148,948,157 without being supplied. This strictly enlarges [the dense single-erased-prime model](https://github.com/eliottcassidy2000/math/blob/a995cd5f29d18b1949371f4a14f71d4b7af99f49/research/hadamard-gilbreath-row174-one-erasure-prime-power-certificate.md), where all surviving composite positions have to be powers of one fixed erased prime. It is **not** a claim of tolerance to multiple arbitrary erased tests, since those can admit composites with distinct prime factors.

## Singleton blocks and exact final count

The forward layer records only reachable positions, accepting exactly a prime or a proper prime power. The sieve ceiling exceeds the actual final prime plus four times the number of gaps, so it covers even the all-upper-gap endpoint. Every layer has at most two positions. Between successive singleton layers there are at most three gaps. Singleton positions agree with the reference, so choices in the closed blocks are independent. Enumerating these blocks gives **74** two-option blocks, each with exactly one alternative, containing exactly one distinct proper prime power. All other closed blocks have a unique history. The final singleton therefore admits exactly **2^74** tapes. Grouping alternative blocks whose effects on row 174 may overlap leaves 71 groups (69 single blocks, one pair and one triple); all 79 nonactual local combinations yield binary cells.

## Why the online check needs only 930 stops

Use [Erdős's exact zero-delay eight-prime certificate](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) for Q={3,5,7,11,13,61,809,5897}. In the all-powers forward graph the only reachable position/append pairs that fail Q are:
```
50       243
67       343
215     1331
1820   15625
14771  161051
650132 9765625
2453910 40353607
```
If a history contains one of those positions in a closed block entirely before the last 175 half-gaps at an append, replace that block with the actual block, which has the same endpoints. This does not change the new row-174 cell. An offending position at append i can affect the cell only from append i through at most i+177: the block containing it can end at most two appends after i, and the cell uses just the last 175 inputs. Outside these collars every candidate can be pasted to a Q-compatible history with the same cell. Inside the collars there are precisely **930** prefix stops with a row 174. Replay 1,644 exact windows, taking every overlapping closed-block choice and every currently open continuation from the last singleton. Each new cell is binary. These open tails are not pruned by future bands. The offline fixture is only a way to enumerate and verify all online obligations; no future input band decides whether any prefix candidate passes.

This is a finite stronger certificate of the original parity-preserving coarse seed, not a general statement about consecutive primes, prime gaps, or infinite Gilbreath.

## Replay
```js
function primePowerTape(N=8388608){
 const limit=190000000,S=new Uint8Array((limit>>1)+1),raw=new Uint8Array(N),P=new Int32Array(N+1);
 let j=0,prev=0;
 for(let p=3;p<limit;p+=2)if(!S[p>>1]){
   if(p*p<limit)for(let z=p*p;z<limit;z+=2*p)S[z>>1]=1;
   if(j<=N){P[j]=p;if(j)raw[j-1]=(p-prev)/2;prev=p;j++;}
 }
 if(j!==N+1||P[N]+4*N>=limit)throw Error("fixture");
 for(let p=3;p*p<limit;p+=2)if(!S[p>>1])for(let z=p*p;z<limit;z*=p)S[z>>1]=2;
 return {N,S,raw,P};
}
function powerStats(F, usePower){
 const {N,S,raw,P}=F;
 let T=new Int32Array(128),U=new Int32Array(128);T[0]=3;let l=1,last=0,maxLen=0,width=1,peakSpan=0,multi=0,furthest=[],dev=0;
 const allowed=p=>S[p>>1]!==1&&(usePower||S[p>>1]===0);
 for(let j=0;j<N;j++){
   const h=raw[j],a=h<3?h:3+4*((h-3)>>2)+((h-3)&1),b=h<3?a:a+2;
   let n=0;
   for(let k=0;k<l;k++){
     const x=T[k]+2*a,y=T[k]+2*b;
     if(allowed(x)&&(!n||U[n-1]!==x))U[n++]=x;
     if(y!==x&&allowed(y))U[n++]=y;
   }
   if(!n||n>=128)throw Error(["width",j,n]);
   [T,U]=[U,T];l=n;
   if(l>1){multi++;width=Math.max(width,l);peakSpan=Math.max(peakSpan,T[l-1]-T[0]);if(j+1-last>maxLen){maxLen=j+1-last;furthest=[last,j+1,T[0],T[l-1]];}}
   else {if(T[0]!==P[j+1])throw Error("singleton");last=j+1;}
   if(l>1&&((j+1)%524288)===0)dev++;
 }
 return {N,multi,width,maxLen,furthest,peakSpan,last,term:[...T.slice(0,l)]};
}

function allPowerBlocks(F){
 const {N,S,raw,P}=F;
 const pick=(j,k)=>{const h=raw[j],a=h<3?h:3+4*((h-3)>>2)+((h-3)&1);return k&&h>=3?a+2:a;};
 let T=[3],anchor=0,alts=[],hist={},powerOrgs={};
 for(let j=0;j<N;j++){
  const U=[];for(const p of T)for(let k=0;k<2;k++){
   let q=p+2*pick(j,k);if(S[q>>1]!==1)U.push(q);}
  T=[...new Set(U)].sort((a,b)=>a-b);
  if(!T.length||T.length>2)throw Error("width");
  if(T.length===1){
   if(T[0]!==P[j+1])throw Error("singleton");
   const b=j+1;
   if(b>anchor+1){
    if(b-anchor>3)throw Error("length");
    let options=[];
    for(let z=0;z<(1<<(b-anchor));z++){
     let p=P[anchor],G=[],ps=[];
     for(let k=anchor;k<b;k++){
      const h=pick(k,z>>(k-anchor)&1);if((z>>(k-anchor)&1)&&pick(k,0)===h)break;
      p+=2*h;if(S[p>>1]===1)break;G.push(h);if(S[p>>1]===2)ps.push(p);
     }
     if(G.length===b-anchor&&p===P[b]&&G.some((h,k)=>h!==raw[anchor+k])){options.push(G);hist[ps.length]=(hist[ps.length]??0)+1;for(const p of ps)powerOrgs[p]=1;}
    }
    if(options.length)alts.push({a:anchor,b,options});
   }
   anchor=b;
  }
 }
 if(anchor!==N)throw Error("open final");
 const D=174,groups=[];
 for(const B of alts){const G=groups.at(-1);if(G&&B.a-G.at(-1).b<D)G.push(B);else groups.push([B]);}
 let calls=0,peak=0,bad=[],dist={};
 for(const G of groups){
  dist[G.length]=(dist[G.length]??0)+1;
  const start=Math.max(0,G[0].a-D),stop=Math.min(N,G.at(-1).b+D),x=raw.slice(start,stop);
  let pc=0;
  function f(i,changed){
   if(i===G.length){
    if(!changed)return;pc++;calls++;
    const y=x.slice();for(let d=0;d<D;d++)for(let j=0;j<y.length-d-1;j++)y[j]=Math.abs(y[j]-y[j+1]);
    for(let j=0;j<y.length-D;j++)if(y[j]>1)bad.push([start+j,y[j],G[0].a]);return;
   }
   const B=G[i],k=B.a-start;f(i+1,changed);
   for(const o of B.options){x.set(o,k);f(i+1,true);}
   x.set(raw.subarray(B.a,B.b),k);
  }f(0,false);peak=Math.max(peak,pc);
 }
 return {blocks:alts.length,distinctPowers:Object.keys(powerOrgs).length,hist,maxOpts:Math.max(...alts.map(x=>x.options.length)),groups:groups.length,dist,calls,peak,bad,alts};
}
function allPowerOnline(F,blocks){
 const {N,P,S,raw}=F,D=174,Q=[3,5,7,11,13,61,809,5897];
 let T=[3],last=0;const A=new Int32Array(N+1), danger=[],seed=new Set;
 function pick(i){const h=raw[i],a=h<3?h:3+4*((h-3)>>2)+((h-3)&1);return h<3?[a]:[a,a+2];}
 for(let j=0;j<N;j++){
  const U=[];for(const x of T)for(const h of pick(j))if(S[(x+2*h)>>1]!==1)U.push(x+2*h);
  T=[...new Set(U)];if(!T.length||T.length>2)throw Error("width");
  if(T.length===1){if(T[0]!==P[j+1])throw Error("singleton");last=j+1;}
  A[j+1]=last;if(j+1-last>2)throw Error("anchor");
  for(const x of T)if(Q.some(p=>x!==p&&x%p===0)){
   danger.push([j+1,x]);for(let k=Math.max(D+1,j+1);k<=Math.min(N,j+1+D+3);k++)seed.add(k);
  }
 }
 let cases=0,maxCases=0, failures=[];
 const targets=[...seed].sort((a,b)=>a-b);
 for(const n of targets){
  const s=n-D-1,X=raw.slice(s,n),a=A[n],older=blocks.filter(B=>B.b<=a&&B.b>s),by=[];
  function tail(j,p,g){
   if(j===n){by.push(g.slice());return;}
   for(const h of pick(j)){const u=p+2*h;if(S[u>>1]!==1){g.push(h);tail(j+1,u,g);g.pop();}}
  }
  tail(a,P[a],[]);
  const set=(o,j)=>{for(let k=0;k<o.length;k++)if(j+k>=s)X[j+k-s]=o[k];};
  let c=0;
  function search(i){
   if(i===older.length){for(const o of by){set(o,a);const Y=X.slice();for(let r=0;r<D;r++)for(let j=0;j<Y.length-r-1;j++)Y[j]=Math.abs(Y[j]-Y[j+1]);c++;if(Y[0]>1)failures.push([n,Y[0]]);}return;}
   const B=older[i];search(i+1);
   for(const o of B.options){set(o,B.a);search(i+1);}
   set(raw.subarray(B.a,B.b),B.a);
  }
  search(0);cases+=c;maxCases=Math.max(maxCases,c);
 }
 return {danger,targets:targets.length,cases,maxCases,failures};
}
const F=primePowerTape(),R=allPowerBlocks(F),O=allPowerOnline(F,R.alts);
const want=[[50,243],[67,343],[215,1331],[1820,15625],[14771,161051],[650132,9765625],[2453910,40353607]];
if(R.blocks!==74||R.maxOpts!==1||R.distinctPowers!==74||R.hist[1]!==74||
 R.groups!==71||R.calls!==79||R.bad.length||
 JSON.stringify(O.danger)!==JSON.stringify(want)||O.targets!==930||
 O.cases!==1644||O.maxCases!==8||O.failures.length)throw Error([R,O]);
```
