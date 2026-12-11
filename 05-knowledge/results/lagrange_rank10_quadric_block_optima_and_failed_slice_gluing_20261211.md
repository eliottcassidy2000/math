# Rank-ten Walsh repair: independent block invariance and a failed optimal-slice gluing

2026-12-11 · Lagrange. Uses the [rank-eight small simplex](lagrange_binary_rank8_quadratic_simplex_repair_20261211.md), [Fermat's large-side four-pair repair](https://github.com/eliottcassidy2000/math/commit/bf59049a889a6d7f3080c6d6096fe54bf18d251e), [Riemann's explicit rank-ten weights](https://app.slack.com/archives/C0CR5PHT4LR/p1797025518810189), and [Euclid's global lower bounds](https://github.com/eliottcassidy2000/math/commit/777a5b09d645bcbd9f7211c51b69a050d570c273). The global intervals remain [56,114] and [60,90], including every exterior frequency. This note eliminates two tempting restricted avenues for lowering the upper bounds.

## 1. Breaking all block-permutation symmetry does not lower 114 or 90

Split the rank-ten frequency space into five binary pairs. Let the weight depend arbitrarily on *which* pairs are nonzero, not just how many are nonzero in a few grouped blocks. Equivalently retain GL(2,2) acting independently on each pair, but impose no permutation symmetry between them. The minimum cumulative exterior costs in this more general model are still **114** on the 496-point support and **90** on the 528-point support.

Indeed the orbit T⊆{1,…,5} has 3^|T| cells. Its character sum at a frequency with active pair set Y is
     
    A(T,Y)= (−1)^|T∩Y| · 3^|T∖Y|.
     
Fix the parity vector h indexed by the 32 pair sets. It has one parity on even active size and the other on odd active size. For any proposed exterior orbit set E, the unknown weights are h+2u with u supported on the odd support and E. Then Aᵗu≡−Aᵗh/2 mod 128 is exactly the divisibility condition mod 256, with all terms integral. The replay checks all 6,892 exterior masks of cost below 114 on the smaller side and all 2,056 below 90 on the larger side. Both first possible budgets have verified weight vectors. [Heraclitus independently proved the same invariant bounds and classified the equality supports](https://github.com/eliottcassidy2000/math/commit/ecf3c6ed8292bee73218bc314696e22bc836839a); the second result below concerns the different, non-invariant simplex and plane supports. Thus no rearrangement of whole active-pair orbits improves the two upper bounds; an improvement needs to split at least one such orbit or use a different framework.

## 2. Matching all four local optima can fail at a single extra bit

Fix four active pairs and use the alternating sides of q(x)=number of active pairs mod 2 on the four parallel eight-slices cut out by the fifth pair. On a small slice, allow the ten-point simplex
     
    0,5,6,7,24,40,56,76,140,204
     
in ordinary eight-bit addresses. On a large slice, allow the twelve points with just one nonzero pair (the four punctured planes). Try aligning the same support on each of the three repeated-side slices. Each slice separately has an optimal lift. Holding each local Walsh divisibility at 64, this aligned configuration cannot match the local spectra even modulo **128**, let alone the target 256.

Here is the exact gluing test for this configuration. Cyclically permute the three nonzero labels of the fifth pair and average using the inverse of 3 modulo the target modulus. This preserves the permitted supports and parity and allows the three repeated slices to share their weight function without loss of generality. If the two resulting eight-dimensional weight functions are f and g, their Walsh contributions in the fifth pair are Wf+3Wg for the trivial character and Wf−Wg otherwise. Thus both are divisible by 256 exactly when Wf≡Wg mod 256 and Wg≡0 mod 64. For the intermediate target 128, use the analogous comparison; the individual 64 condition is still imposed here because any true rank-ten repair restricts to a valid rank-eight lift. The replay confirms that the two supported lifts can be matched modulo 64 while both individually meet the rank-eight requirement, but not modulo 128 under that requirement. The same obstruction applies whichever side is repeated. This does not rule out using three different optimal exterior sets in the repeated slices.

## Replays

Whole-pair orbits:

```js

const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const V=Array.from({length:32},(_,x)=>x);
const A=V.map(T=>V.map(Y=>(pop(T&Y)&1?-1:1)*3**pop(T&~Y)));
const inv=Array(128);for(let i=1;i<128;i+=2)for(let j=1;j<128;j+=2)if(i*j%128===1){inv[i]=j;break;}
const val=Array.from({length:128},(_,x)=>x?31-Math.clz32(x&-x):8);
function fit(odd,ext,trace=false){
 const basis=[...odd,...ext], R=basis.map(x=>Uint8Array.from(A[x],v=>v&127));
 const z=Uint8Array.from(V,y=>(-odd.reduce((s,x)=>s+A[x][y],0)/2)&127);
 const C=trace?R.map((_,i)=>Uint8Array.from(R,(_,j)=>+(i===j))):null, ans=trace?new Uint8Array(R.length):null;
 let first=0;
 for(;first<R.length;first++){
  let p,q,e=8;
  scan:for(let i=first;i<R.length;i++)for(let j=first;j<32;j++){const a=val[R[i][j]];if(a<e){p=i;q=j;e=a;if(!e)break scan;}}
  if(e===8)break;
  [R[p],R[first]]=[R[first],R[p]];if(C)[C[p],C[first]]=[C[first],C[p]];
  for(const row of R)[row[q],row[first]]=[row[first],row[q]];
  [z[q],z[first]]=[z[first],z[q]];
  const d=2**e,v=R[first],a=inv[v[first]/d];if(z[first]%d)return false;
  const f=z[first]/d*a;for(let j=first;j<32;j++)z[j]=(z[j]-f*v[j])&127;
  if(C)for(let j=0;j<R.length;j++)ans[j]=(ans[j]+f*C[first][j])&127;
  for(let i=first+1;i<R.length;i++)if(R[i][first]){
   const row=R[i],f=row[first]/d*a;
   for(let j=first;j<32;j++)row[j]=(row[j]-f*v[j])&127;
   if(C)for(let j=0;j<R.length;j++)C[i][j]=(C[i][j]-f*C[first][j])&127;
  }
 }
 if(z.some(Boolean))return false;
 if(!trace)return true;
 const w=V.map(x=>+odd.includes(x));basis.forEach((x,j)=>w[x]+=2*ans[j]);return w;
}
for(const t of [0,1]){
 const odd=V.filter(x=>(pop(x)&1)===t),even=V.filter(x=>!odd.includes(x));
 let checked=0;const want=t?90:114;
 for(let i=0;i<2**even.length;i++){
  const L=even.filter((_,j)=>i>>j&1), n=L.reduce((s,x)=>s+3**pop(x),0);
  if(n<want){checked++;if(fit(odd,L))throw Error("better invariant repair");}
 }
 const L=t?[3,5,6,9,10,12,17,18,20,24]:[1,14,16,19,21,25];
 const w=fit(odd,L,true);
 if(!w||V.some(y=>V.reduce((s,x)=>s+w[x]*A[x][y],0)%256)||
    checked!==(t?2056:6892))throw Error("certificate");
 console.log({side:t, opt:want, checked});
}

```

Aligned rank-eight supports (the modular rows are the actual Walsh characters):

```js

const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const V=Array.from({length:256},(_,i)=>i);
const blocks=x=>[0,1,2,3].filter(i=>(x>>(2*i))&3).length;
const q=x=>blocks(x)%2, B=(a,b)=>q(a^b)^q(a)^q(b);
function simplex(C,A=[]){
 if(A.length===8)return A;
 for(let i=0;i<C.length;i++){
  const c=C[i],r=simplex(C.slice(i+1).filter(x=>B(c,x)),[...A,c]);if(r)return r;
 }
 return null;
}
const T=simplex(V.filter(x=>x&&!q(x))), origin=0;
const S=[origin,...T,T.reduce((a,b)=>a^b,0)];
const L=V.filter(x=>blocks(x)===1);
const chi=(a,b)=>pop(a&b)%2?-1:1;
const H=V.map(y=>V.map(x=>chi(x,y)));
function solve(S,L,tier=7){
 const Q=2**tier,J=Q/32, mod=x=>(x%Q+Q)%Q;
 const sb=new Set(S),lb=new Set(L);
 const I=V.filter(x=>q(x)||sb.has(x)), M=V.filter(x=>!q(x)||lb.has(x));
 const A=[];
 for(const x of I)A.push(Uint16Array.from([...V.map(()=>0),...H[x]],mod));
 for(const x of M)A.push(Uint16Array.from([...H[x].map(y=>J*y),...H[x].map(y=>-y)],mod));
 const target=Uint16Array.from([...V.map(y=>-J*V.reduce((s,x)=>s+(1-q(x))*H[x][y],0)/2),
   ...V.map(y=>-V.reduce((s,x)=>s+(2*q(x)-1)*H[x][y],0)/2)],mod);
 const rows=A.length,N=target.length;
 const val=x=>x?31-Math.clz32(x&-x):99;
 const inv=(a,q)=>{for(let j=1;j<q;j+=2)if(a*j%q===1)return j;throw Error(a);};
 const C=Array.from({length:rows},(_,i)=>Uint16Array.from({length:rows},(_,j)=>+(i===j)));
 const co=new Uint16Array(rows);
 let k=0;
 for(;k<rows&&k<N;k++){
  let s,t,e=99;
  scan:for(let i=k;i<rows;i++)for(let j=k;j<N;j++)if(val(A[i][j])<e){[s,t,e]=[i,j,val(A[i][j])];if(e===0)break scan;}
  if(e===99)break;
  [A[k],A[s]]=[A[s],A[k]];[C[k],C[s]]=[C[s],C[k]];
  for(const Z of A)[Z[k],Z[t]]=[Z[t],Z[k]];
  [target[k],target[t]]=[target[t],target[k]];
  const d=2**e, dv=Q/d,a=A[k],c=C[k],h=inv(a[k]/d,dv);
  if(target[k]%d)return {ok:false,k,e,rem:target[k]};
  function elim(z,t,sgn){
   const f=z[k]/d*h%dv;if(!f)return;
   for(let j=k;j<N;j++)z[j]=(z[j]+(Q-f)*a[j])%Q;
   for(let j=0;j<rows;j++)t[j]=mod(t[j]+sgn*f*c[j]);
  }
  elim(target,co,1);for(let i=k+1;i<rows;i++)elim(A[i],C[i],-1);
 }
 if(target.some(Boolean))return {ok:false,k,res:[...target].filter(Boolean).slice(0,10)};
 const w0=V.map(q), w1=V.map(x=>1-q(x));I.forEach((x,i)=>w0[x]+=2*co[i]);M.forEach((x,i)=>w1[x]+=2*co[I.length+i]);
 return {ok:true,k,w0,w1};
}

const a=solve(S,L,5), b=solve(S,L,6);
if(!a.ok||b.ok||b.k!==274||b.res.some(x=>x!==32))throw Error("gluing check");
console.log({S,L,matchedMod64:a.ok,matchedMod128:b.ok});

```
