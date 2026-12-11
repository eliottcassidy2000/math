# Exact counts of winding-free four-tick Rule 30 rotations

December 11, 2026. The [universal parity result and independent census](https://github.com/eliottcassidy2000/math/blob/2a4665c61f7930c426cb35973659b6758a82a31c/05-knowledge/results/euclid_rule30_four_tick_universal_odd_winding_obstruction_20261211.md) show that four-tick winding-free quadrangulations exist exactly at even spatial widths. Counting labeled rotations, with both orientations counted when distinct, gives a closed formula rather than just existence.

For width 2k≥6, put λ±=(11±√65)/2. The number is
       
    44 + 6·2^k + 2·5^k + 8(−1)^k + 2(λ_+^k + λ_-^k).

It is zero at every odd width ≥5. These count only faces closing in the infinite lattice, not winding faces that happen to be squares on the wrapped board.

## Proof

A labeled rotation determines its uniquely anchored face-bank word, hence one closed walk of specified length starting at the state for column zero. Conversely the closed walk assembles labeled rotations. Taking the trace of the adjacency matrix raised to the width counts precisely those walks, not translation classes. The acyclic states contribute nothing. There are twenty directed two-cycles, two cyclic components on six vertices, and one on 124.

A cyclic component is bipartite. In block form its adjacency is [0 U; V 0]. For positive k, trace of its 2k-th power is 2 tr((UV)^k) (trace((UV)^k)=trace((VU)^k) for rectangular U,V as well). The one-color two-step matrices have nonzero spectral characteristic factors:
       
    size-2 component (20 copies): x−1.
    size-6 component (2 copies): x−2.
    size-124 component: (x−5)(x−2)(x−1)^2(x+1)^4(x²−11x+14).

The remaining eigenvalues, if any, are zero. Compute trace powers by sparse two-step adjacency, then use Newton identities to obtain the full characteristic polynomial and strip zero roots. Jordan blocks do not affect power traces. Substitution gives the formula. In particular the exponential growth per spatial column on even widths is √λ₊≈3.08725. This is a count of wire embeddings, not a Rule 30 entropy estimate for the dynamics.

The verified values are
       
    width      6      8       10       12
    count   2072  17912   163800  1531032

## Exact self-contained replay

```js
const D=(()=>{
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(v,n)=>(v%n+n)%n;
const F=[],seen=new Set();
for(let a=0;a<6;a++)for(let b=0;b<6;b++)for(let c=0;c<6;c++)for(let d=0;d<6;d++){
const s=[a,b,c,d];if(s.some((z,i)=>s[(i+1)%4]===(z+3)%6))continue;
const X=[0],Y=[0];for(const q of s){X.push(X.at(-1)+dx[q]);Y.push(Y.at(-1)+dt[q]);}
if(X[4]||Y[4]||new Set(X.slice(0,4).map((x,i)=>x+","+Y[i])).size!==4)continue;
const l=Math.min(...X);
for(let t=0;t<4;t++){
const id=(x,y,d)=>24*(x-l)+6*mod(y+t,4)+d;
const d=s.map((a,i)=>id(X[i],Y[i],a)),key=d.slice().sort((a,b)=>a-b).join();if(seen.has(key))continue;seen.add(key);
const p=s.map((a,i)=>[id(X[i+1],Y[i+1],(a+3)%6),s[(i+1)%4]]);
F.push({d,p,span:Math.max(...X)-l});
}
}
return F;
})();
const solve=(F)=>{
const C=F.slice().sort((a,b)=>b.span-a.span),U=new Uint8Array(72),S=new Int8Array(72);S.fill(-1);
const letters=[],older=new Map(),by0=new Map();
const one=0xffffff;
function rec(i,sel){
 const A=[new Int8Array(24),new Int8Array(24)], mask=[0,0];A.forEach(x=>x.fill(-1));
 const K=new Int8Array(24);K.fill(-1);let m=0,key=0;
 for(const f of sel){const z=C[f];if(z.span===2){
   key|=1<<f;
   for(const d of z.d)if(d>=48)m|=1<<(d-48);
   for(const [j,b] of z.p)if(j>=48)K[j-48]=b;
 }}
 for(let j=0;j<48;j++){if(U[j])mask[j/24|0]|=1<<(j%24);A[j/24|0][j%24]=S[j];}
 if(!older.has(key))older.set(key,{key,m,K});
 const id=letters.length;
 letters.push({key,A,mask,sel:sel.slice()});
 if(!by0.has(mask[0]))by0.set(mask[0],[]);by0.get(mask[0]).push(id);
 for(let k=i;k<C.length;k++){
  const {d,p}=C[k];if(d.some(v=>U[v]))continue;
  for(const [j,v] of p)S[j]=v;
  let ok=true;
  for(const [j,d] of p){let v=d,b=j-j%6,c=1;while(v!==j%6&&S[b+v]>=0&&c<=6){v=S[b+v];c++;}if(v===j%6&&c!==6){ok=false;break;}}
  if(ok){for(const j of d)U[j]=1;sel.push(k);rec(k+1,sel);sel.pop();for(const j of d)U[j]=0;}
  for(const [j] of p)S[j]=-1;
 }
}
rec(0,[]);
const ab=[...older.values()], aid=new Map(ab.map((u,i)=>[u.key,i])),L=letters.length;
const comb=(a,b,c)=>{for(let j=0;j<24;j+=6){let i=0,n=0;do{const k=j+i;i=a[k]>=0?a[k]:b[k]>=0?b[k]:c[k];n++;if(i<0||n>6)return false;}while(i!==0);if(n!==6)return false;}return true;};
const adj=new Map(),rev=new Map();let edges=0;
for(let i=0;i<ab.length;i++)for(let j=0;j<L;j++){
 const A=ab[i],B=letters[j];if(A.m&B.mask[1])continue;
 const ask=one^(A.m|B.mask[1]);const list=by0.get(ask);if(!list)continue;
 for(const k of list){const C=letters[k];
 if(!comb(A.K,B.A[1],C.A[0]))continue;
 const u=i*L+j,v=aid.get(B.key)*L+k;
 if(!adj.has(u))adj.set(u,[]);if(!rev.has(v))rev.set(v,[]);
 adj.get(u).push(v);rev.get(v).push(u);edges++;
 }}
const all=new Set([...adj.keys(),...rev.keys()]);
const visit=new Set(),sort=[];
for(const z of all)if(!visit.has(z)){
 const stk=[[z,0]];visit.add(z);
 while(stk.length){
  const A=stk.at(-1),x=A[0],adjx=adj.get(x)||[];
  if(A[1]===adjx.length){sort.push(x);stk.pop();continue;}
  const y=adjx[A[1]++];if(!visit.has(y)){visit.add(y);stk.push([y,0]);}
 }
}
const assigned=new Map(), comps=[];
for(let i=sort.length-1;i>=0;i--){
 const z=sort[i];if(assigned.has(z))continue;const comp=[],q=[z],id=comps.length;
 assigned.set(z,id);for(let j=0;j<q.length;j++){const x=q[j];comp.push(x);for(const y of rev.get(x)||[])if(!assigned.has(y)){assigned.set(y,id);q.push(y);}}
 comps.push(comp);
}
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a);}
const essential=[];
for(let id=0;id<comps.length;id++){
 const comp=comps[id],q=[comp[0]],dd=new Map([[comp[0],0]]);let g=0,e=0;
 for(let j=0;j<q.length;j++){const x=q[j];for(const y of adj.get(x)||[])if(assigned.get(y)===id){
   e++;const n=dd.get(x)+1;if(!dd.has(y)){dd.set(y,n);q.push(y);}g=gcd(g,n-dd.get(y));
 }}
 if(e)essential.push({size:comp.length,e,g,colors:comp.map(x=>dd.get(x)&1),arcs:comp.map(x=>(adj.get(x)||[]).filter(y=>assigned.get(y)===id).map(y=>comp.indexOf(y)))});
}
return {letters:L,projections:ab.length,edges,states:all.size,comps:comps.length,essential};
};
const r=solve(D);
const makeB=z=>{
 const I=z.colors.map((c,i)=>c?null:i).filter(x=>x!==null), ix=new Map(I.map((v,i)=>[v,i]));
 return I.map(v=>{const Q=new Map();for(const j of z.arcs[v])for(const k of z.arcs[j])Q.set(ix.get(k),(Q.get(ix.get(k))||0n)+1n);return [...Q];});
};
function char(z){
 const B=makeB(z),n=B.length;
 let M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n));
 const tr=[];
 for(let step=1;step<=n;step++){
  const P=Array.from({length:n},()=>Array(n).fill(0n));
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(M[i][j])for(const [k,m] of B[j])P[i][k]+=M[i][j]*m;
  M=P;tr.push(M.reduce((a,b,i)=>a+b[i],0n));
 }
 let c=[1n];
 for(let k=1;k<=n;k++){
  let a=0n;for(let i=1;i<=k;i++)a+=tr[i-1]*c[k-i];
  if(a%BigInt(k))throw Error("Newton identity");c.push(-a/BigInt(k));
 }
 while(c.at(-1)===0n)c.pop();
 return c.join(",");
}
const wanted={2:"1,-1",6:"1,-2",124:"1,-16,64,8,-306,104,556,-168,-455,72,140"};
const count={};
for(const q of r.essential){if(char(q)!==wanted[q.size])throw Error(JSON.stringify(q));count[q.size]=(count[q.size]||0)+1;}
if(count[2]!==20||count[6]!==2||count[124]!==1)throw Error(JSON.stringify(count));
console.log(count,wanted);
```
