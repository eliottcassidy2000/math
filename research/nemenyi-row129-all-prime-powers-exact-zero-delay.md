# Exact zero-lookahead recovery starts at row 129

In the [all-odd-prime-powers coarse language](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md), **129 is the least uniform row determined exactly at the moment of arrival** through 8,388,608 half-gaps. This statement concerns equality with the actual difference row, not whether that row is binary. The final prefix is already [determined at row 51](https://github.com/eliottcassidy2000/math/blob/a2ecf3e29b49a449abe66868f63c1d2c0041fb64/research/euler-row174-all-prime-powers-row51-confluence.md), and [one band of lookahead suffices at row 51](https://github.com/eliottcassidy2000/abstract-structures/blob/9f6a27e0138accce35f2831333822161356b3bd0/abstract-concepts/gilbreath-row51-one-band-exact-online-lag.md).

**Sharp witness.** At append 4,692,521, the genuine predecessor is 80,420,117 and the genuine arriving prime is 80,420,269. Its half-gap is 76. The same band also allows 78, ending at 80,420,273, itself an actual prime. Replacing only that last half-gap changes the rightmost row-128 value from 0 to 2. Trial division on the suffix of 130 genuine primes starting at 80,418,181 and ending at 80,420,269, followed by literal differences on the 129 gaps, independently reproduces the discrepancy. Hence even allowing genuine prime candidates only does not give a smaller uniform row at zero lookahead. Equality at any smaller uniform row would imply equality at 128 by further differencing.

**Completeness.** At each stop, split every history at the latest forced singleton position. Closed-block choices before it are independent. For histories with no nonactual closed-block choices, advance the actual difference diagonal and test every still-open altered tail against it. There were 327,022 such tail checks, with at most two nonactual open histories in this pass. The tails are not pruned by their future. A nonactual closed block [a,b) can only affect the new cell at orders through 174 on stops from b to b+174, since the largest tested cone has 175 inputs. The union comprises 12,676 stops. At each, replay every relevant nonactual closed combination jointly with every currently open tail, for 14,010 further exact windows. The highest order of any discrepancy is 128, with exactly one comparison differing there. Checking only the new rightmost cell at each stop suffices for the whole row at every stop: any earlier rightmost cell was already checked on a wider set of prefixes. This is finite and does not imply a sharp online recovery threshold for the eight-prime panel, which allows many more composites than the prime-power language.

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
function onlineEquality(F,blocks,R=174){
 const {N,P,S,raw}=F,T=new Int32Array(8),U=new Int32Array(8),actual=new Uint8Array(R+1),A=new Int32Array(N+1);
 let tn=1;T[0]=3;let aux=[],last=0,peakAux=0,max=-1,witness=null,steps=0;
 const comparisons=new Uint32Array(R+1);
 function low(j){const h=raw[j];return h<3?h:3+4*((h-3)>>2)+((h-3)&1);}
 function child(u,h,k){const a=new Uint8Array(R+1);a[0]=h;for(let r=1;r<=k;r++)a[r]=Math.abs(u[r-1]-a[r-1]);return a;}
 function check(b,a,k,n,g,p){
  for(let r=0;r<=k;r++)if(b[r]!==a[r]){comparisons[r]++;if(r>max){max=r;witness={r,n,g,p,actual:a[r],candidate:b[r]};}}
 }
 for(let j=0;j<N;j++){
  const h=raw[j],l=low(j),u=h<3?h:l+2,k=Math.min(j,R);
  let m=0;
  for(let z=0;z<tn;z++){
   const x=T[z]+2*l,y=T[z]+2*u;
   if(S[x>>1]!==1&&(!m||U[m-1]!==x))U[m++]=x;
   if(y!==x&&S[y>>1]!==1)U[m++]=y;
  }
  if(!m||m>2)throw Error(["width",j,m]);
  tn=m;T[0]=U[0];if(m>1)T[1]=U[1];
  let fresh=[];
  if(m>1){
   const heads=[...aux,{p:P[j],g:[],a:actual}];
   for(const v of heads)for(const e of l===u?[l]:[l,u]){
    const p=v.p+2*e;if(S[p>>1]===1||(!v.g.length&&e===h))continue;
    fresh.push({p,g:v.g.concat(e),a:child(v.a,e,k)});
   }
   if(!fresh.length)throw Error("lost histories");
   peakAux=Math.max(peakAux,fresh.length);
  }else{last=j+1;if(T[0]!==P[j+1])throw Error("singleton");}
  A[j+1]=last;
  let old=actual[0];actual[0]=h;
  for(let r=1;r<=k;r++){const q=actual[r],e=old-actual[r-1];actual[r]=e<0?-e:e;old=q;}
  for(const z of fresh){check(z.a,actual,k,j+1,z.g,z.p);steps++;}
  aux=fresh;
 }
 const targets=new Set;
 for(const B of blocks)for(let n=B.b;n<=Math.min(N,B.b+R);n++)targets.add(n);
 let exact=0;
 for(const n of [...targets].sort((a,b)=>a-b)){
  const a=A[n],k=Math.min(n-1,R),s=n-k-1,X=raw.slice(s,n);
  const older=blocks.filter(B=>B.b<=a&&B.b>s);
  const base=X.slice();
  function diag(x){
   const y=x.slice(),z=new Uint8Array(k+1);
   for(let r=0;r<=k;r++){z[r]=y[k-r];for(let q=0;q<k-r;q++)y[q]=Math.abs(y[q]-y[q+1]);}
   return z;
  }
  const baseline=diag(base),tails=[];
  function tail(i,p,t){
   if(i===n){tails.push([t,p]);return;}
   const l=low(i);for(const h of raw[i]<3?[l]:[l,l+2]){const q=p+2*h;if(S[q>>1]!==1)tail(i+1,q,t.concat(h));}
  }
  tail(a,P[a],[]);
  function put(values,j){for(let q=0;q<values.length;q++)if(j+q>=s)X[j+q-s]=values[q];}
  function rec(i,chosen){
   if(i===older.length){if(!chosen.length)return;
    for(const [t,p] of tails){put(t,a);check(diag(X),baseline,k,n,{closed:chosen,tail:t},p);exact++;}return;
   }
   const B=older[i];rec(i+1,chosen);
   for(const o of B.options){put(o,B.a);rec(i+1,chosen.concat([[B.a,o]]));}
   put(raw.subarray(B.a,B.b),B.a);
  }
  rec(0,[]);
 }
 return {max,witness,steps,peakAux,targets:targets.size,exact,comparisons:[...comparisons]};
}
const F=primePowerTape(),B=allPowerBlocks(F),r=onlineEquality(F,B.alts);
if(B.blocks!==74||B.bad.length||r.max!==128||r.steps!==327022||
 r.targets!==12676||r.exact!==14010||r.comparisons[128]!==1||
 r.witness.n!==4692521||r.witness.p!==80420273)throw Error(r);
```
