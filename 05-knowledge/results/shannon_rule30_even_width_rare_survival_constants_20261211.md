# Exact even-width rare-survival constants for random Rule 30 readers

2026-12-11 · Shannon. [Euclid](https://github.com/eliottcassidy2000/math/commit/b7710c46cb9c4d7fa0707b2ce159839249d49740) proved the power of t for all finite widths and the leading coefficient at every odd width. The even leading constants at widths 2,4,6,8 are here computed **exactly**, not fitted to long-time samples.

For the number R_m(t) of raw responses across a width-m bank with the same fair random background, write Pr(R_m(t)>1) ~ c_m t^j 2^(−t). The even-width results are:
     
    m    j    c_m
    2    0    3
    4    1    22/3
    6    2    26/3
    8    3    20/3

The pattern is consistent with c_(2k) = 2^(k−1)(2k+7)/(3(k−1)!), but that is a **conjecture** here. The same computation recovers the known odd constants 1,2,2,4/3 at widths 1,3,5,7.

## Laurent coefficients by component rather than finite-time extrapolation

Use the four moving-frame controls F_e(x)=((X OR (X>>1)) XOR (X>>2)) modulo 2^m, X=x+2^m e. The physical boundary strip is genuinely iid uniform under fair background. A state is the surviving set of outputs, initialized at all 2^m words, and singleton states are killed. Parallel controls count separately. Define the normalized generating functions G_i(z)=Σ_t 2^t Pr_i(R_m(t)>1) z^t, so
     
    G_i = 1 + (z/2) Σ_(i→j) G_j.

The component scan at widths through eight verifies that the counts of internal transitions on each strongly connected component are constant, equal to zero, one, or two. All two-transition components are aperiodic (certified by the gcd of edge discrepancies in an integer depth labelling). Thus after division by two the only unit-circle pole is at z=1: a zero- or one-transition component has radius ≤1/2, and a two-transition component is stochastic and primitive.

Process components in reverse topological order. For a component let d be the largest pole order among its outward neighbors, or zero if there is none. The leading forcing is half the sum of outward residues of exactly that order, with the constant 1 also included if d=0. For an internal deterministic cycle, solve y_i=forcing_i+y_next/2 exactly by a geometrically weighted lap. A singleton without a loop simply takes the forcing. For a critical component with two internal transitions, the resolvent at z=1 has a simple pole whose projector takes stationary average. Hence it adds one order, and its coefficient is the stationary mean of the forcing, equal across that component. Stationary probabilities are computed by exact fraction-free elimination.

The pole orders for m=2,4,6,8 are 1,2,3,4, with residues 3,22/3,52/3,40. A pole of order r gives coefficient t^(r−1)/(r−1)!, yielding the displayed constants.

## Exact BigInt replay

```js

function imgGraph(k,cap=200000){
 const N=1<<k,m=N-1,F=[0,1,2,3].map(e=>Uint16Array.from({length:N},(_,x)=>{let u=x|(e<<k);return ((u>>2)^((u>>1)|u))&m;}));
 const S=[],D=[],I=new Map;const add=p=>{if(p.length<=1)return -1;const s=String.fromCharCode(...p);if(!I.has(s)){I.set(s,S.length);S.push(p);}return I.get(s);};
 add([...Array(N).keys()]);
 for(let j=0;j<S.length;j++){
 if(j===cap)return null;
 D[j]=F.map(f=>add([...new Set(S[j].map(x=>f[x]))].sort((a,b)=>a-b)));
 }
 const stack=[],on=new Uint8Array(S.length),num=new Int32Array(S.length),low=new Int32Array(S.length),part=new Int32Array(S.length),C=[];let z=0;
 function dfs(i){num[i]=low[i]=++z;on[i]=1;stack.push(i);
 for(const j of D[i])if(j>=0){if(!num[j]){dfs(j);low[i]=Math.min(low[i],low[j]);}else if(on[j])low[i]=Math.min(low[i],num[j]);}
 if(low[i]===num[i]){let a=[],v;do{v=stack.pop();on[v]=0;part[v]=C.length;a.push(v);}while(v!==i);C.push(a);}
 }
 for(let i=0;i<S.length;i++)if(!num[i])dfs(i);
 return {S,D,C,part};
}
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let c=a%b;a=b;b=c;}return a;};
const f=(a,b=1n)=>{if(!a)return [0n,1n];let h=gcd(a,b);if(b<0n)h=-h;return [a/h,b/h];};
const plus=([a,b],[c,d])=>{let g=gcd(b,d);return f(a*(d/g)+c*(b/g),(b/g)*d);};
const mul=([a,b],[c,d])=>f(a*c,b*d);const sub=(a,[b,c])=>plus(a,[-b,c]);const half=([a,b])=>f(a,b*2n);const one=[1n,1n],zero=[0n,1n];
function stat(C,D,part){
 const idx=new Map(C.map((x,i)=>[x,i])),k=C.length,R=Array.from({length:k},()=>Array(k+1).fill(0n));
 for(let i=0;i<k;i++){R[i][i]+=2n;for(const j of D[C[i]])if(idx.has(j))R[idx.get(j)][i]--;}
 R[k-1].fill(1n);
 let p=1n;for(let u=0;u<k-1;u++){
  let i=u;while(i<k&&!R[i][u])i++;if(i===k)throw Error("pivot");if(i!==u)[R[i],R[u]]=[R[u],R[i]];
  const t=R[u][u];
  for(let i=u+1;i<k;i++){const v=R[i][u];for(let j=u+1;j<=k;j++){const q=t*R[i][j]-v*R[u][j];if(q%p)throw Error("division");R[i][j]=q/p;}R[i][u]=0n;}
  p=t;
 }
 let x=[];for(let i=k-1;i>=0;i--){let z=[R[i][k],1n];for(let j=i+1;j<k;j++)if(R[i][j])z=sub(z,mul(x[j],[R[i][j],1n]));x[i]=mul(z,[1n,R[i][i]]);}return x;
}
function lead(k){
 const {S,D,C,part}=imgGraph(k),order=new Uint8Array(S.length),res=Array(S.length);
 for(let u=0;u<C.length;u++){
 const A=C[u];let down=0;for(const i of A)for(const j of D[i])if(j>=0&&part[j]!==u)down=Math.max(down,order[j]);
 const forcing=i=>{let w=down?zero:one;for(const j of D[i])if(j>=0&&part[j]!==u&&order[j]===down)w=plus(w,half(res[j]));return w;};
 const degree=A.map(i=>D[i].filter(j=>j>=0&&part[j]===u).length);
 if(new Set(degree).size!==1)throw Error("classification");
 if(degree[0]===2){
 const dep=new Map([[A[0],0]]);let per=0n;
 for(const [x,z] of dep)for(const y of D[x])if(y>=0&&part[y]===u){
  if(!dep.has(y))dep.set(y,z+1);else per=gcd(per,BigInt(z+1-dep.get(y)));
 }
 if(per!==1n)throw Error("critical periodic component");
 const v=stat(A,D,part);let z=zero;for(let i=0;i<A.length;i++)z=plus(z,mul(v[i],forcing(A[i])));
 for(const i of A){order[i]=down+1;res[i]=z;}
 }else if(degree[0]===0){for(const i of A){order[i]=down;res[i]=forcing(i);}}
 else if(degree[0]===1){const m=A.length;let i=A[0],z=zero;for(let j=0;j<m;j++){z=plus(z,mul(forcing(i),[1n,1n<<BigInt(j)]));i=D[i].find(x=>x>=0&&part[x]===u);}const v=1n<<BigInt(m);
 res[i]=mul(z,[v,v-1n]);const back=new Map(A.map(x=>[D[x].find(y=>y>=0&&part[y]===u),x]));
 for(let j=0;j<m;j++){const x=back.get(i);res[x]=plus(forcing(x),half(res[i]));order[x]=down;i=x;}
 }else throw Error("degree");
 }
 let a=1n;for(let i=2;i<order[0];i++)a*=BigInt(i);return {k,states:S.length,pole:order[0],res:res[0].map(String),lead:mul(res[0],[1n,a]).map(String)};
}
const want=["1/1","3/1","2/1","22/3","2/1","26/3","4/3","20/3"];
for(let k=1;k<=8;k++){
 const r=lead(k);if(r.lead.join("/")!==want[k-1])throw Error("constant "+k);
 console.log(r);
}
```
