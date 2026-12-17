# Keeping the runner score changes the sparse thirteen-clock lift

The [unrestricted second-digit lift](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md) needs six arcs at 3 or two arcs at 13. The runner-style score adds the constraint E·1=0 on the correction. Under that constraint the 13-adic minimum becomes **three**, with one rational edit valid at every precision. At 3, the score-preserving mod-9 minimum is **between nine and ten**, with the nine-edge case not decided here.

## Prime 13: one triangle at all depths

A skew correction of support one or two cannot have zero row sums over a field, since its support has a degree-one vertex. Correct along the triangle 0→1→2→0 with coefficient t. This preserves row sums exactly. Remove vertex 12; the other 12 standard basis vectors followed by the all-ones vector make a unimodular frame, so the full form is the displayed principal form plus a radical line. Its Pfaffian is 351+63t, checked at t=0,1 below. Linearity holds because a triangle circulation is a decomposable alternating form, whose exterior square is zero. At t=−39/7, the Pfaffian vanishes over the rationals, and t is 13-integral and divisible by 13. Modulo 13 five unit planes survive, so the corrected rational form has rank exactly ten and splits into just five integral planes at every 13-adic precision. The three physical addresses are optimal already mod 169. Interestingly t is also divisible by 3, but this only keeps five planes at 3, not the three-plane target.

## Prime 3: why the matching cannot be balanced

The restricted bracket defect on the seven-dimensional first-digit kernel has rank six. A score-preserving correction on v active vertices has the all-ones vector on those v vertices in its radical, so v≥7. Its support has minimum degree two, hence at least v edges. A score-preserving correction has no bridge: sum the divergences on one shore of a bridge to force that edge to zero.

For seven edges the support is therefore a single 7-cycle or a triangle plus a 4-cycle. For eight edges it is either a union of two cycles or an 8-cycle, or it has seven active vertices. The latter means one degree-four vertex (two cycles meeting there), or two degree-three vertices (a theta, possibly with a disjoint triangle). The theta's three paths carry equal coefficients when oriented from one endpoint to the other, since over F₃ the only three nonzero scalars summing to zero are all equal. A pair of cycles sharing one vertex is covered by the cycle-pair test. Translating the cyclic labels fixes one vertex on the long cycle, or one theta endpoint, at 0. The resulting finite search excludes each of these cases. An explicit ten-edge correction is checked in the replay. These are weighted second digits, not changes of tournament signs at the first digit.

## Exact replay
~~~js
const data=function data(p){
const n=13,D=new Set([1,3,7,8,9,11]),A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:D.has((j-i+n)%n)?1:-1));
const mod=x=>(x%p+p)%p,R=A.map(v=>v.map(mod)),piv=[];
for(let j=0;j<n;j++){let i=piv.length,t=R.findIndex((v,k)=>k>=i&&v[j]);if(t<0)continue;[R[i],R[t]]=[R[t],R[i]];const u=Array.from({length:p},(_,v)=>v).find(v=>mod(v*R[i][j])===1);R[i]=R[i].map(x=>mod(x*u));for(let k=0;k<n;k++)if(k!==i){const c=R[k][j];R[k]=R[k].map((x,l)=>mod(x-c*R[i][l]));}piv.push(j);}
const K=[];for(let f=0;f<n;f++)if(!piv.includes(f)){const v=Array(n).fill(0);v[f]=1;piv.forEach((j,i)=>v[j]=mod(-R[i][f]));K.push(v);}
const proj=fn=>K.flatMap((u,i)=>K.slice(i+1).map(v=>fn(u,v)));
const target=proj((u,v)=>mod(-u.reduce((s,x,i)=>s+x*A[i].reduce((z,y,j)=>z+y*v[j],0),0)/p));
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push({ij:[i,j],v:proj((u,v)=>mod(u[i]*v[j]-u[j]*v[i]))});
return {K,E,target,p};
};
const D=data(3),mk=v=>v.reduce(([a,b],x,i)=>[a+(x===1?2**i:0),b+(x===2?2**i:0)],[0,0]),T=mk(D.target);
const add=(a,b,c,d)=>[(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];
const hash=([a,b])=>a+b*2**21,M=Array.from({length:13},()=>Array(13));
for(const x of D.E){const v=mk(x.v),[i,j]=x.ij;M[i][j]=v;M[j][i]=[v[1],v[0]];}
function cyc(V,mask,length,a,b,call){
 const u=V.at(-1);
 if(V.length===length){call(add(a,b,...M[u][V[0]]),V);return;}
 for(let j=V[0]+1;j<13;j++)if(!(mask>>j&1)){
  V.push(j);cyc(V,mask|1<<j,length,...add(a,b,...M[u][j]),call);V.pop();
 }
}
function bank(k){
 const H=new Set();
 for(let i=0;i<=13-k;i++)cyc([i],1<<i,k,0,0,z=>H.add(hash(z)));
 return H;
}
for(const k of [7,8])cyc([0],1,k,0,0,z=>{if(hash(z)===hash(T))throw Error("single cycle");});
for(const [a,b] of [[3,4],[3,5],[4,4]]){
 const H=bank(a);
 for(let i=0;i<=13-b;i++)cyc([i],1<<i,b,0,0,([x,y])=>{
  if(H.has(hash(add(...T,y,x))))throw Error("pair of cycles");
 });
}
const H=bank(3);
function theta(L,t,mask,u,len,a,b,withTriangle){
 if(!L.length){
  for(const [q,r] of [[a,b],[b,a]])
   if(withTriangle?H.has(hash(add(...T,r,q))):hash([q,r])===hash(T))throw Error("theta");
  return;
 }
 if(len===L[0]-1){theta(L.slice(1),t,mask,0,0,...add(a,b,...M[u][t]),withTriangle);return;}
 for(let j=1;j<13;j++)if(!(mask>>j&1))
   theta(L,t,mask|1<<j,j,len+1,...add(a,b,...M[u][j]),withTriangle);
}
for(const L of [[1,2,2],[1,2,5],[1,3,4],[2,2,4],[2,3,3]])
 for(let t=1;t<13;t++)theta(L,t,1|(1<<t),0,0,0,0,L[2]===2);
const w=[[0,4,2],[0,9,2],[0,10,2],[1,4,1],[1,6,2],[2,10,1],[2,11,2],[6,12,2],[9,11,1],[9,12,1]];
let q=[0,0],s=Array(13).fill(0);
for(const [i,j,x] of w){q=add(...q,...(x===1?M[i][j]:M[j][i]));s[i]+=x;s[j]-=x;}
if(hash(q)!==hash(T)||s.some(x=>x%3))throw Error("ten-edge witness");
const F=new Set([1,3,7,8,9,11]);
const A=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>i===j?0:F.has((j-i+13)%13)?1:-1));
function pf(I){
 if(!I.length)return 1;
 const [i,...J]=I;
 return J.reduce((s,j,t)=>s+(-1)**t*A[i][j]*pf(J.filter(x=>x!==j)),0);
}
const I=Array.from({length:12},(_,i)=>i);
if(pf(I)!==351)throw Error("base Pfaffian");
for(const [i,j] of [[0,1],[1,2],[2,0]]){A[i][j]++;A[j][i]--;}
if(pf(I)!==414)throw Error("slope");
~~~
