# Ten arc edits are necessary and sufficient for the balanced ternary second digit

For the cyclic sign matrix A on Z/13 with positive differences {1,3,7,8,9,11}, preserve every runner score (row sum) and every entry modulo 3. Over Z/9, the smallest support of an edit that retains exactly three unit alternating planes and no additional planes is **ten**. This closes the 9–10 bracket of the [score-preserving sparse lift](https://github.com/eliottcassidy2000/math/commit/aa8b994fc4c186210581a000151e43589b0c280a). The edits are weighted second digits, not tournament arc reversals.

## Linear test and complete support cases

Write an edit as 3E, with E alternating modulo 3. If K=ker(A mod 3), the residual block after splitting off the three unit alternating planes vanishes precisely when
```
u^T E v = −(u^T A v)/3 mod 3   for u,v in a lifted basis of K .
```
This follows by choosing a basis whose last seven coordinates reduce to K: cross terms with the first six coordinates are multiples of 3 and their Schur-complement product is zero mod 9. Row-sum preservation is E·1=0 mod 3. The displayed target has rank six. Consequently, the support touches at least seven vertices, since the active all-ones vector is in the kernel of a balanced correction. And it touches no more vertices than edges: each nonzero vertex has at least two incident edges, as its sum is zero.

* For seven or eight active vertices, translate one to zero. For each candidate active set use the fundamental triangles through zero as a basis of its complete-graph circulation space. Solve the target equations by row elimination over F3 and visit every vector of free coefficients. For seven vertices the consistent systems have no free coefficient; for eight vertices they have six. The search meets 1,475 consistent systems including repeated translated supports, and 3,655 free assignments with at most nine inner (non-root) edges. After reinstating the unique root spokes, none has at most nine total edges. This single search replaces the need to classify theta and multi-cycle supports on those active sets.
* With nine vertices and at most nine edges, all degrees are two, so there are only four types: one 9-cycle, disjoint cycles of lengths 3+6 or 4+5, or three disjoint triangles. The balance law propagates a common nonzero coefficient along a cycle; reversing its traversal accounts for the only other coefficient. The replay visits every such circulation. For single cycles rotate labels so zero is present. In triple searches zero can be assumed in the first triangle. The disjoint-mask test is retained for all multipart cases. In particular 19,958,400 oriented 9-cycles through zero were checked.

## Exact score-preserving witness and the next digit

The earlier ten-edge witness is the union of the three paths from 0 to 9
```
(0,4,1,6,12,9),  (0,9),  (0,10,2,11,9).
```
Give these paths edit coefficients 3 times (2,2,−4) in the indicated direction, and extend skew-symmetrically. All internal divergences vanish, and the path coefficients sum to zero, so the scores are preserved over the integers. Its reduction is the verified mod-9 repair. This particular support does **not** work at mod 27: any lift retaining its second digits assigns path coefficients 3 times (u,v,−u−v) with u,v each congruent to 2 mod 3. All nine resulting choices modulo 9 leave a nonzero residual mod 27 after unit pivot elimination. This does not rule out a different ten-edge support at mod 27.

## Exact replay for the exclusion

The data/packing helpers are adapted from the earlier linear test, retaining the actual modular basis and the named arcs. Execute as the body of a function or a Node script.
```js

const small=(()=>{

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

const D=data(3), mod=x=>(x%3+3)%3,T=D.target,E=Object.fromEntries(D.E.map(x=>[x.ij.join(),x.v])),q=(a,b)=>a<b?E[[a,b].join()]:E[[b,a].join()].map(x=>mod(-x));
let cases=0,test=0,ans;
function run(V){
const [z,...L]=V, B=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){const a=L[i],b=L[j];B.push({a,b,c:q(z,a).map((x,k)=>mod(x+q(a,b)[k]+q(b,z)[k]))})}
const M=T.map((t,k)=>[...B.map(x=>x.c[k]),t]),Q=B.length,P=[],F=[];
for(let f=0;f<Q;f++){let i=P.length,h=M.findIndex((r,z)=>z>=i&&r[f]);if(h<0){F.push(f);continue}[M[i],M[h]]=[M[h],M[i]];M[i]=M[i].map(x=>mod(x*M[i][f]));for(let y=0;y<M.length;y++)if(y!==i&&M[y][f]){const t=M[y][f];M[y]=M[y].map((x,k)=>mod(x-t*M[i][k]));}P.push(f);}
if(M.slice(P.length).some(r=>r[Q]))return;
if(P.length!==15)throw Error("unexpected feasible defect rank "+P.length);
cases++;let best;
for(let mask=0;mask<3**F.length;mask++){
let m=mask,h=Array(Q).fill(0),n=0;
for(const f of F){h[f]=m%3;m=Math.floor(m/3);n+=+(h[f]>0);}
for(let i=0;i<P.length;i++){let s=M[i][Q];for(const f of F)s-=M[i][f]*h[f];h[P[i]]=mod(s);n+=+(h[P[i]]>0);}
if(n>9)continue;
const C=Array(13).fill(0),W=[];
for(let i=0;i<Q;i++)if(h[i]){const {a,b}=B[i];W.push([a,b,h[i]]);C[a]+=h[i];C[b]-=h[i];}
for(const i of L)if(mod(C[i]))W.push([z,i,mod(C[i])]);
test++;if(W.length<=9){ans=W;return;}
}}
function gen(V,m,k){if(ans)return;if(!k){run(V);return;}for(let i=m;i<=13-k;i++)gen([...V,i],i+1,k-1);}
gen([0],1,6);gen([0],1,7);
return {cases,test,ans};
})();
const large=(()=>{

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

let witness=null, tally={};
const hit=(a,b)=>a===T[0]&&b===T[1];
let count=0;
function test9(u,mask,depth,a,b,V){
 if(witness)return;
 if(depth===9){const [x,y]=add(a,b,...M[u][0]);count++;if(hit(x,y))witness=[V.slice()];return;}
 for(let j=1;j<13;j++)if(!(mask>>j&1)){
  V.push(j);test9(j,mask|1<<j,depth+1,...add(a,b,...M[u][j]),V);V.pop();
 }
}
function make(k){
 const H=new Map();
 for(let i=0;i<=13-k;i++)cyc([i],1<<i,k,0,0,(z,V)=>{
  const h=hash(z),mask=V.reduce((m,x)=>m|1<<x,0);if(!H.has(h))H.set(h,[]);H.get(h).push([mask,V.slice(),z]);
 });
 return H;
}
for(const [a,b] of [[3,6],[4,5]]){
 const H=make(a);let checks=0;
 for(let i=0;i<=13-b;i++)cyc([i],1<<i,b,0,0,([x,y],V)=>{
  checks++;if(witness)return;const mask=V.reduce((m,z)=>m|1<<z,0);
  const u=H.get(hash(add(...T,y,x)))?.find(z=>(z[0]&mask)===0);
  if(u)witness=[u[1],V.slice()];
 });tally[a+":"+b]=checks;
}
if(!witness){
 const H=make(3),L=[...H.values()].flat();let checks=0;
 for(const [m,V,[a,b]] of L)if(m&1)for(const [q,W,[c,d]] of L)if(!(q&m)&&!witness){
  const [x,y]=add(a,b,c,d);
  checks++;const u=H.get(hash(add(...T,y,x)))?.find(z=>(z[0]&(m|q))===0);
  if(u)witness=[V,W,u[1]];
 }tally.triple=checks;
}
if(!witness)test9(0,1,1,0,0,[0]);tally.single=count;
return {witness,tally};
})();
console.log(small,large);
if(small.ans || large.witness)throw Error("support at most nine survives");
if(small.cases!==1475 || small.test!==3655 || large.tally.single!==19958400 || large.tally.triple!==31680)throw Error("search counts");
```

The structural comparison is with the [runner score and frieze](https://github.com/eliottcassidy2000/math/commit/324fcc31fa83c5869501b8d4d59cc6541876b467): losing the score permits a six-edge matching, whereas retaining it restricts the perturbations to cycle space. As in the [shared-middle Gilbreath fold](https://github.com/eliottcassidy2000/math/commit/9cc40a8c1b49cb83bb8511467be757013a3a7043), retaining the common address changes the admissible move; the frieze calculation asserts no descent or prime-run property.
