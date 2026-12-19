# Exact elapsed-share Laurent remainders, through the two leading poles

[Euler's single-pole theorem](https://github.com/eliottcassidy2000/math/blob/1003d04023f5206c6ffa1027ea89b72963fba059/research/rule30-elapsed-share-all-laurent-orders-single-pole.md) gives degree floor(K/8) for the top K+1 orders and gives the polar value at losses 8j. The same finite transfer gives the **two leading pole terms for every loss remainder**, including a systematic dropped order at losses 8j+3.

Let v=1−u⁴ and write K=8j+r, 0≤r≤7. For j≥1, at any fourth root of unity, the exact-cost series at loss K satisfies

    f_(8j+r)(u) = α_r(u)/v^(j+1) + γ_r(j,u)/v^j + O(v^(1−j)).

| r | α_r(u) | γ_r(j,u) |
|---:|---|---|
|0|1|2−j|
|1|u|(2−j)u|
|2|1|2−j|
|3|0|u|
|4|1|2−j+(j−1)u²|
|5|u³|u|
|6|1|3−j+(j−1)u²|
|7|u|(2−j)u+2u³|

Thus at remainder 3 the pole order is exactly **j**, not j+1. At remainder 5 the secondary term is **u**, independent of j, even though the main term is supported on slack class 3 modulo four. At j=0 the leading α_r still applies, and loss 3 has no pole at all.

For a fixed residue c of exact slack, b=4n+c, these give the first two binomial-polynomial terms:
`α_r[c] binom(n+j,j) + γ_r(j)[c] binom(n+j−1,j−1)`.
For j≥2 the remaining eventual polynomial has degree at most j−2; at j=1 these two terms are eventually exact. Brackets denote coefficients of the indicated powers of u in the displayed representatives of degree <4.

## Proof: propagate a first jet in the slack variable

Expand Laurent atoms exactly as before, and mark losses by y. The sole pole-bearing state is 1579. Split paths into a first entrance I to that state, first returns R from it, an exit O avoiding another return, and the regular contribution whose paths never hit it. The pole part is H/(1−R) with H=IO. All these arrays are finite at a fixed loss because the graph off this state has no zero-loss cycle. Write R=u⁴+y⁸J with J beginning at u¹⁶.

The finite replay works modulo v², not just at u⁴=1. Multiplying a term by u^s shifts its residue modulo four and multiplies its jet by (1−v)^floor((residue+s)/4). Its exact checks give:
- H_r=α_r(1−v) modulo v² for 0≤r≤7;
- J₀=1−4v, J₁,…,J₇=0 modulo v²;
- modulo v, the entries of H at 8,…,15 are `(6,6u,6,u,6,u+5u³,7,6u+2u³)`;
- modulo v, J₈=3, J₁₂=u², and the other J entries from 8 to 15 vanish.

In the expansion H/(v−y⁸J), only the terms with j or j−1 returns can affect the two displayed pole orders at loss 8j+r. The j-return term contributes α_r/v^(j+1) and −(4j+1)α_r/v^j. With j−1 returns its numerator modulo v is
`H_(8+r)+(j−1)(3α_r+u²α_(r−4))`,
where missing α entries are zero. This yields the table. The two sources of a secondary contribution really can cancel: at remainder 5 the u³ terms sum to zero. Treating the denominator orders as independent without the first jet would miss this shift.

Archive connections: [gap-share's two pole families](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md) distinguish actual poles from apparent degrees; [the minimum excursion remainder table](https://github.com/eliottcassidy2000/math/blob/ccb90386db0a379c30ad0df2f54e95dbbb77ec38/research/rule30-all-remainder-leading-coefficients-gap-counts.md) likewise reveals a phase-changing term once the headline degree is fixed; [the Rule 150 exact birth CDF](https://github.com/eliottcassidy2000/math/blob/893d581cf2b63a4898011987cffc76912ec6d5bb/research/rule150-exact-dyadic-cdf-of-common-birth-limit.md) shows why tracking the aligned correction rather than only the limit matters. These are finite strip counts under alternation, not a result that the actual singleton center alternates.

## Node replay

~~~js

function fullGapGraph(w){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const marks=new Int32Array(N),buf=new Uint32Array(N);let stamp=0;
 function step(S,b){
  stamp++;let n=0;
  for(let i=0;i<S.length;i++){
   const s=S[i];if((s&1)!==b)continue;const x=F(s,0,0),y=F(s,0,1);
   for(const z of [F(x,1,0),F(x,1,1),F(y,1,0),F(y,1,1)])if(marks[z]!==stamp){marks[z]=stamp;buf[n++]=z;}
  }
  return buf.slice(0,n).sort();
 }
 
const least=step(Uint32Array.from({length:N},(_,i)=>i),1);
function key(S){let a=0,b=0;for(let i=0;i<S.length;i++){a=(a+Math.imul(S[i]+1,2654435761^(i<<4)))|0;b=Math.imul(31,b)^S[i];}return S.length+":"+a+":"+b;}
const Q=[least],seen=new Map([[key(least),[0]]]),E=[];
for(let i=0;i<Q.length;i++){
 let S=Q[i];E[i]=[];
 for(let gap=1;gap<=4;gap++){
  S=step(S,0);const R=step(S,1);if(!R.length){E[i].push(-1);continue;}
  const k=key(R),a=seen.get(k)??[];let z=a.find(u=>R.every((v,j)=>v===Q[u][j]));
  if(z===undefined){z=Q.length;Q.push(R);a.push(z);seen.set(k,a);}
  E[i].push(z);
 }
}
return E;
}
function gapPot(E,W){
 const P=new Int32Array(E.length);
 for(let i=0;i<E.length;i++){let hit=false;
  for(let u=0;u<E.length;u++)for(let g=0;g<4;g++){const v=E[u][g];if(v>=0&&P[v]<P[u]+W[g]){P[v]=P[u]+W[g];hit=true;}}
  if(!hit)return P;
 }
 throw Error("positive cycle");
}
function critical(E){
 const C=[2813,1548,2109,2620],pred=new Map(C.map((x,i)=>[x,[3,4,1,1][i]]));
 const is=(a,g)=>pred.get(a)===g;
 return {C,pred,is};
}
function excursion(E,W){
 const {C,is}=critical(E), F=new Set(C),P=gapPot(E,W),base=E.length+1;
 const ans=[];
 for(const root of C){
  const M=E.length,D=new Int32Array(M).fill(1<<28),Par=Array(M),seen=new Uint8Array(M);let best=1<<28,R=null;
  const relax=(a,g,D0)=>{
   const b=E[a][g-1];if(b<0)return;
   const d=D0+base*(P[b]-P[a]-W[g-1])+1;
   if(F.has(b)){if(d<best){best=d;R=[a,b,g];}return;}
   if(d<D[b]){D[b]=d;Par[b]=[a,g];}
  };
  for(let g=1;g<=4;g++)if(!is(root,g))relax(root,g,0);
  for(;;){
   let a=-1,d=best;for(let i=0;i<M;i++)if(!seen[i]&&D[i]<d){d=D[i];a=i;}
   if(a<0)break;
   seen[a]=1;
   for(let g=1;g<=4;g++)relax(a,g,d);
  }
  if(R){let [a,b,g]=R,word=[g];while(a!==root){let [i,j]=Par[a];word.push(j);a=i;}ans.push({root,end:b,slack:Math.floor(best/base),word:word.reverse().join("")});}
 }
 return ans;
}

function atomTable(E,W){
 const P=gapPot(E,W),C=critical(E);
 const Z=E.map((r,a)=>r.flatMap((v,g)=>v>=0&&P[v]===P[a]+W[g]?[[v,g+1]]:[]));
 const A=E.map((r,a)=>r.flatMap((v,g)=>v>=0&&P[v]>P[a]+W[g]?[[v,P[v]-P[a]-W[g]]]:[]));
 const I=1+Math.max(...A.flatMap(row=>row.map(x=>x[1]))),D=new Int32Array(E.length*4).fill(-1),V=new Uint8Array(D.length);
 function deep(a,k){const p=a*4+k;if(D[p]>=0)return D[p];if(V[p])throw Error("cycle");
  V[p]=1;let m=0;for(const [v,g] of Z[a]){const l=C.is(a,g)?k+1:0;if(l<4)m=Math.max(m,1+deep(v,l));}
  V[p]=0;return D[p]=m;
 }
 const H=Math.max(...E.map((_,a)=>deep(a,0)));
 const T=[],F=[];
 for(let a=0;a<E.length;a++){
  let X=new Map([[a,1n]]),recent=[],S=new Map(),G=[],F0=[];
  for(let j=0;j<=H+4;j++){
   const M=new Map();let n=0n;
   for(const [v,b] of X){n+=b;for(const [i,s] of A[v]){const k=i*I+s;M.set(k,(M.get(k)??0n)+b);}}
   G.push(n-(j>=4?F0[j-4]:0n));F0.push(n);
   let prev=recent[j%4]??new Map();recent[j%4]=M;
   for(const [k,v] of M){let d=v-(prev.get(k)??0n);if(d){if(!S.has(k))S.set(k,[]);S.get(k).push([j+1-4,d]);}}
   for(const [k,v] of prev)if(!M.has(k)&&v){if(!S.has(k))S.set(k,[]);S.get(k).push([j+1-4,-v]);}
   const Y=new Map();for(const [v,b] of X)for(const [i] of Z[v])Y.set(i,(Y.get(i)??0n)+b);X=Y;
  }
  let k=G.findLastIndex(v=>v!==0n);
  F.push(G.flatMap((v,i)=>v!==0n?[[i-4,v]]:[]));
  T.push([...S].map(([k,v])=>[Math.floor(k/I),k%I,v]));
 }
 return {H,T,F};
}


function elapsedLossAtoms(A,K){
 const C=Int32Array.from(A.F,r=>2*r.at(-1)[0]);let pass;
 for(let j=0;j<C.length;j++){
   let ch=false;for(let a=0;a<C.length;a++)for(const [b,s,R] of A.T[a]){
    const d=C[b]+2*R.at(-1)[0]-3*s;if(d>C[a]){C[a]=d;ch=true;}
   }if(!ch){pass=j;break;}
 }
 if(C[0]!==86||pass===undefined)throw Error("potential");
 function merge(R,anchor){
  const M=new Map();for(const [u,c] of R)for(let l=anchor-2*u;l<=K;l+=8){if(l<0)throw Error("negative loss");M.set(l,(M.get(l)??0n)-c);}
  return [...M].filter(a=>a[1]);
 }
 const T=A.T.map((R,a)=>R.flatMap(([b,s,P])=>merge(P,C[a]-C[b]+3*s).map(([d,x])=>[b,s,d,x]))),F=A.F.map((P,a)=>merge(P,C[a]));
 return {T,F,C};
}
const zz=()=>[0n,0n,0n,0n,0n,0n,0n,0n], one=()=>[1n,0n,0n,0n,0n,0n,0n,0n];
function plusShift(v,w,s,z){for(let i=0;i<4;i++){const j=(i+s)%4,L=BigInt(Math.floor((i+s)/4));v[j]+=w[i]*z;v[j+4]+=(w[i+4]-L*w[i])*z;}return v;}
function mult4(a,b){const z=zz();for(let i=0;i<4;i++){plusShift(z,b,i,a[i]);for(let j=0;j<4;j++)z[(i+j)%4+4]+=a[i+4]*b[j];}return z;}
function polmul(A,B,K){const T=Array.from({length:K+1},zz);
 for(let i=0;i<=K&&i<A.length;i++)for(let j=0;j+i<=K&&j<B.length;j++)plusShift(T[i+j],mult4(A[i],B[j]),0,1n);
 return T;
}
function firstTransfers(A,K,h=1579){
 const {T,F}=A,n=T.length,deg=new Uint16Array(n),Q=[];
 for(let a=0;a<n;a++)if(a!==h)for(const [b,s,d] of T[a])if(!d&&b!==h)deg[b]++;
 for(let a=0;a<n;a++)if(a!==h&&!deg[a])Q.push(a);
 for(let i=0;i<Q.length;i++)for(const [b,s,d] of T[Q[i]])if(!d&&b!==h&&!--deg[b])Q.push(b);
 if(Q.length!==n-1)throw Error("zero-loss DAG");
 function flow(start,exit){
  const L=Array.from({length:K+1},()=>new Map()),U=Array.from({length:K+1},zz);
  function step(b,j,v,s,c){
   if(j>K)return;
   if(b===h){if(!exit)plusShift(U[j],v,s,c);}
   else {const q=L[j].get(b)??zz();plusShift(q,v,s,c);L[j].set(b,q);}
  }
  if(start===h){
   for(const [b,s,d,k] of T[h])step(b,d,one(),s,k);
   if(exit)for(const [d,k] of F[h])plusShift(U[d],one(),0,k);
  }else L[0].set(start,one());
  for(let l=0;l<=K;l++)for(const a of Q){
   const v=L[l].get(a);if(!v||!v.some(x=>x))continue;
   if(exit)for(const [d,k] of F[a])if(l+d<=K)plusShift(U[l+d],v,0,k);
   for(const [b,s,d,k] of T[a])step(b,l+d,v,s,k);
  }
  return U;
 }
 return {I:flow(0,false),R:flow(h,false),O:flow(h,true)};
}

const E=fullGapGraph(21),K=23,A=elapsedLossAtoms(atomTable(E,[-2,-3,9,-5]),K);
const {I,R,O}=firstTransfers(A,K),H=polmul(I,O,15),J=R.slice(8);
const fmt=x=>x.map(r=>r.map(String)), a=fmt(H.slice(0,8)),b=fmt(H.slice(8).map(x=>x.slice(0,4))),
 c=fmt(J.slice(0,8)),d=fmt(J.slice(8).map(x=>x.slice(0,4)));
const base=[["1","0","0","0","-1","0","0","0"],["0","1","0","0","0","-1","0","0"],["1","0","0","0","-1","0","0","0"],["0","0","0","0","0","0","0","0"],["1","0","0","0","-1","0","0","0"],["0","0","0","1","0","0","0","-1"],["1","0","0","0","-1","0","0","0"],["0","1","0","0","0","-1","0","0"]];
const jr=[["1","0","0","0","-4","0","0","0"],["0","0","0","0","0","0","0","0"],["0","0","0","0","0","0","0","0"],["0","0","0","0","0","0","0","0"],["0","0","0","0","0","0","0","0"],["0","0","0","0","0","0","0","0"],["0","0","0","0","0","0","0","0"],["0","0","0","0","0","0","0","0"]];
const e={"B":[["6","0","0","0"],["0","6","0","0"],["6","0","0","0"],["0","1","0","0"],["6","0","0","0"],["0","1","0","5"],["7","0","0","0"],["0","6","0","2"]],"RC":[["3","0","0","0"],["0","0","0","0"],["0","0","0","0"],["0","0","0","0"],["0","0","1","0"],["0","0","0","0"],["0","0","0","0"],["0","0","0","0"]]};
if(JSON.stringify(a)!==JSON.stringify(base)||JSON.stringify(c)!==JSON.stringify(jr)||
   JSON.stringify(b)!==JSON.stringify(e.B)||JSON.stringify(d)!==JSON.stringify(e.RC))
 throw Error("jet transfer");
console.log(JSON.stringify({a,b,c,d}));
~~~
