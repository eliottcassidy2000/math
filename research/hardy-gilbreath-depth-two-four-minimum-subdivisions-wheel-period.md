# Minimum depth-2/4 Gilbreath tapes: the bridge and the wheel have a longer clock

The [forced-zero theorem](https://github.com/eliottcassidy2000/math/blob/9b867db7c8881d1317ad2333a179b05414e611b4/research/gilbreath-depth-two-four-exact-span-and-shared-zero.md) gives the optimal half-span at each s≥12. This census keeps both orientations, expands every allowable bridge subdivision, and separately counts the union of allowed starting phases.

* Before subdivision the number of optimal tapes by s mod 12 is (2,2,2,1,2,2,2,1,1,1,3,1).
* After subdivision the count by number of inserted bridge sites has minimal period 60. For instance at s≡14 mod 60 its generating polynomial is 2(1+z)^4, but at s≡2 mod 60 it is 2+8z+10z²+4z³. At s≡22 mod 60 there are at most four inserted sites; in the other four phases congruent to 10 mod 12 there can be five.
* The number of start residues mod 2310 allowing at least one optimum has minimal period 60 as well. The maximum is 16 residues at s≡58 mod 60, where counting each collapsed tape separately would give 30 tape/phase incidences. Adding subdivisions cannot enlarge the union, since each such phase already passes the collapsed tape.

The census is exact for local admissibility, not actual primes. A positive period-12 span does not determine the bridge or its start-phase union.

## Replay and completeness

Use the source's reduction to the forced geometry and enumerate its cap. In those minimum tapes a bridge, if present, has length at most 12 half-units, so insertions add at most 11 sites to at most 12 existing sites. Therefore only primes through 23 can matter. In half-unit coordinates the odd-prime sieve has exponent period dividing 3960, the lcm of their orders of 2. Use the first 60 exponents for the collapsed templates and the start union, then check every phase of the longer period for the full subdivision count. For the short wheel we translate the *physical* offsets, restoring their factor 2.

```js
const R=1024,cap=39,H=[18,33,30,39,18,33,36,30,18,35,30,30];
function T(x){let A=[x];while(x.length>1){x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));A.push(x)}return A;}
function v(x){if(!x)return Infinity;let n=0;while(x%2===0){x/=2;n++;}return n;}
function drop(A){return A.findIndex((x,i)=>i>0&&x[0]<A[i-1][0]);}
const O=[];
function add(C,L){if(C>cap)return;let P=[[0,0]];for(const[u,v]of L){let[a,b]=P.at(-1);P.push([a+u,b+v]);}O.push([C,P,L]);}
for(let a=1; a<=cap; a++)for(let b=a+1;6*b+2*a<=cap;b++)for(let e=1;6*b+a+2*e<=cap;e++){
 const A=T([a,R+b,7*R+b,R+b,e]),B=T([a,R+b,3*R+b,5*R+b,e]);
 if(drop(A)!==4||drop(B)!==2||!A[4][0]||!B[2][0]||A.some((r,i)=>r.some((x,j)=>v(x)!==v(B[i][j]))))continue;
 const X=[[0,a],[1,b],[7,b],[1,b],[0,e]],Y=[[0,a],[1,b],[3,b],[5,b],[0,e]],C=6*b+2*a+2*e;
 for(const [L,M]of [[X,Y],[Y,X]]){
  if(e===a)add(C-a,[...L,...M.slice(1)]);
  add(C,[...L,...M]);
  for(let g=1;C+g<=cap;g++)add(C+g,[...L,[0,g],...M]);
 }
}

const ps=[3,5,7,11,13,17,19,23],M=2310;
const pow=(s,p)=>{let u=1;for(let j=0;j<s-2;j++)u=2*u%p;return u;};
let Z=[],U=[];
for(let s=12;s<72;s++){
 const W=O.filter(([C,A])=>C===H[s%12]&&ps.slice(0,4).every(p=>new Set(A.map(([a,b])=>(a*pow(s,p)+b)%p)).size<p));
 const L=[...new Map(W.map(w=>[JSON.stringify(w[2]),w])).values()]; Z.push(L);
 const S=new Set();
 for(const [C,A] of L){
  const u=pow(s,M),B=A.map(([a,b])=>2*(a*u+b));
  for(let t=0;t<M;t++)if(B.every(v=>[2,3,5,7,11].every(p=>(t+v)%p)))S.add(t);
 }
 U.push(S.size);
}
if(U.join()!=="4,5,4,4,8,8,12,6,4,3,10,5,5,3,6,8,10,10,5,4,3,4,12,4,5,4,5,12,8,6,5,5,4,3,14,5,6,5,3,12,6,9,6,4,4,3,16,6,5,3,3,8,8,6,12,5,5,4,10,4")throw Error("start counts");
if(Z.slice(0,12).map(z=>z.length).join()!=="2,2,2,1,2,2,2,1,1,1,3,1")throw Error("collapsed counts");
const F=[];
for(let i=0;i<3960;i++){
 const s=i+12,A0=Z[i%60],us=ps.map(p=>pow((s-2)%(p-1)+2,p)),B=Array(12).fill(0);
 for(const [C,A,L] of A0){
  const width=L.length===11?L[5][1]:1;
  if(width>12||A.length>12)throw Error("cap");
  const base=ps.map((p,k)=>A.reduce((m,[a,b])=>m|(1<<((a*us[k]+b)%p)),0));
  const clean=T=>T.every((t,k)=>t!==(1<<ps[k])-1);
  if(!clean(base))continue;
  const opts=[];
  for(let j=1;j<width;j++){
   const V=ps.map((p,k)=>1<<((A[5][0]*us[k]+A[5][1]+j)%p));
   if(clean(V.map((v,k)=>v|base[k])))opts.push(V);
  }
  function rec(j,n,T){
   if(j===opts.length){B[n]++;return;}
   rec(j+1,n,T);let X=T.map((t,k)=>t|opts[j][k]);if(clean(X))rec(j+1,n+1,X);
  }
  rec(0,0,base);
 }
 F.push(B.slice(0,1+B.findLastIndex(x=>x)).join());
}
if(F.slice(0,60).join(";")!=="2;2;2,8,12,8,2;1,3,2;2;2,1;2,3,1;1;1;1;3,10,18,14,4;1;2;2;2,8,12,8,2;1,3,3,1;2;2,1;2,3,1;1;1;1;3,10,20,20,10,2;1;2;2;2,8,12,8,2;1,3,3,1;2;2,1;2,3,1;1;1;1;3,10,20,20,10,2;1;2;2;2,8,12,8,2;1,3,3,1;2;2,1;2,3,1;1;1;1;3,10,20,20,10,2;1;2;2;2,8,10,4;1,3,3,1;2;2,1;2,3,1;1;1;1;3,10,20,20,10,2;1"||F.some((z,i)=>z!==F[i%60]))throw Error("subdivision counts");
if([1,2,3,4,5,6,10,12,15,20,30].some(d=>[U,F].some(V=>V.every((x,i)=>x===V[i%d]))))throw Error("period");
```
