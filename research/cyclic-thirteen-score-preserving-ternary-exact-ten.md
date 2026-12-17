# Exactly ten score-preserving comparisons for the ternary thirteen clock

This closes the [9–10 bracket](https://github.com/eliottcassidy2000/math/blob/aa8b994fc4c186210581a000151e43589b0c280a/research/cyclic-thirteen-score-preserving-lift-sparse-triangle.md). Preserving every first-digit sign and all runner scores, while keeping the cyclic thirteen chart on three determinant planes modulo 9, takes **exactly ten** second-digit comparisons. Without the score constraint it takes six. At prime 13 it takes three with scores fixed, already solved at every depth by one rational triangle circulation.

The correction E over F₃ must have row sums zero and restore a prescribed rank-six alternating form on the first-digit kernel. With nine or fewer nonzero edges, its support has v between 7 and 9: rank six plus the all-ones direction imply v≥7, while minimum degree two implies v≤9. By cyclic translation we may include vertex 0.

- For v=7 or 8, parametrize all balanced corrections by triangles (0,i,j). On each support vertex set, solve the actual affine syndrome by row reduction and enumerate its free parameters. There are 707 attainable marked 7-sets and 768 attainable marked 8-sets (all rank 15). This tests 560,579 candidates, none with at most nine nonzero comparisons.
- For v=9, all degrees are two, so the only possibilities are 9, 3+6, 4+5, and 3+3+3. Check the latter three with syndrome sums. For the nine-cycle, cut at the vertex four steps from 0 and meet in the middle on the common endpoint and syndrome; the paths may share only their endpoints. This checks 11,880 four-step paths and 95,040 five-step paths; none joins.

The ten-edge witness in the previous note has a literal score-preserving integer version for mod 9: the three paths (0,9), (0,4,1,6,12,9), and (0,10,2,11,9) form a theta. Give the first path correction +6 and the other two corrections −3, along the written orientations. The actual integer row sums cancel at both ends. This need not retain rank six over the rationals; only the restriction defining the mod-9 lift is asserted.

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
const D=data(3),M=new Map(D.E.map(x=>[x.ij.join(),x.v])),mod=x=>(x%3+3)%3;
function graph(V){
 const C=[];
 for(let a=1;a<V.length;a++)for(let b=a+1;b<V.length;b++){
  const i=V[a],j=V[b];C.push([i,j,M.get([0,i].join()).map((x,k)=>mod(x+M.get([i,j].join())[k]-M.get([0,j].join())[k]))]);
 }
 const N=C.length,K=D.target.length,R=Array.from({length:K},(_,i)=>[...C.map(x=>x[2][i]),D.target[i]]),P=[];
 for(let j=0;j<N;j++){
  const a=P.length,b=R.findIndex((w,k)=>k>=a&&w[j]);if(b<0)continue;
  [R[a],R[b]]=[R[b],R[a]];if(R[a][j]===2)R[a]=R[a].map(x=>mod(2*x));
  for(let k=0;k<K;k++)if(k!==a&&R[k][j]){const t=R[k][j];R[k]=R[k].map((x,h)=>mod(x-t*R[a][h]));}
  P.push(j);
 }
 if(R.slice(P.length).some(w=>w[N]))return;
 if(P.length!==15)throw Error("rank");
 H[V.length]++;
 const F=Array.from({length:N},(_,i)=>i).filter(i=>!P.includes(i)),x=Array(N).fill(0);
 function visit(t){
  if(t<F.length){for(let q=0;q<3;q++){x[F[t]]=q;visit(t+1);}return;}
  tested++;
  P.forEach((j,i)=>x[j]=mod(R[i][N]-F.reduce((a,h)=>a+R[i][h]*x[h],0)));
  let seen=0,row=Array(13).fill(0);
  for(let l=0;l<N;l++)if(x[l]){seen++;const [i,j]=C[l];row[i]+=x[l];row[j]-=x[l];}
  seen+=V.slice(1).filter(j=>mod(row[j])).length;
  if(seen<=9)throw Error("small support");
 }
 visit(0);
}
let tested=0;const H={7:0,8:0};
function subsets(k,i,V){if(!k)return graph(V);for(let j=i;j<=13-k;j++)subsets(k-1,j+1,[...V,j]);}
subsets(6,1,[0]);subsets(7,1,[0]);if(H[7]!==707||H[8]!==768||tested!==560579)throw Error("affine totals");

const nine=function nine(D){
const mk=v=>v.reduce(([a,b],x,i)=>[a+(x===1?2**i:0),b+(x===2?2**i:0)],[0,0]),T=mk(D.target);
const add=(a,b,c,d)=>[(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];
const hash=([a,b])=>a+b*2**21,M=Array.from({length:13},()=>Array(13));for(const x of D.E){const v=mk(x.v),[i,j]=x.ij;M[i][j]=v;M[j][i]=[v[1],v[0]];}
const H=Array.from({length:13},()=>new Map());let W=null,ct=[0,0];
function go(k,i,mask,z,V,call){
 if(!k)return call(i,mask,z,V);
 for(let j=1;j<13;j++)if(!(mask>>j&1)){
  V.push(j);if(go(k-1,j,mask|1<<j,add(...z,...M[i][j]),V,call))return true;V.pop();
 }return false;
}
go(4,0,1,[0,0],[0],(i,m,z,V)=>{++ct[0];const k=hash(z);if(!H[i].has(k))H[i].set(k,[]);H[i].get(k).push([m,V.slice()]);});
go(5,0,1,[0,0],[0],(i,m,z,V)=>{++ct[1];for(const [n,U] of H[i].get(hash(add(...T,...z)))||[])if((m&n)===(1|1<<i)){W=[U,V.slice()];return true;}});
return {W,ct};
};
const z=nine(D);if(z.W||z.ct.join()!=="11880,95040")throw Error("cycle");
const neg=x=>x.map(v=>mod(-v)),sum=(a,b)=>a.map((x,i)=>mod(x+b[i])),target=D.target.join();
const E=(i,j)=>i<j?M.get([i,j].join()):neg(M.get([j,i].join()));
function bank(k){
 const H=new Map();
 function go(V,S){
  if(V.length===k){const u=sum(S,E(V.at(-1),V[0]));H.set(u.join(),u);return;}
  for(let i=V[0]+1;i<13;i++)if(!V.includes(i))go([...V,i],sum(S,E(V.at(-1),i)));
 }
 for(let i=0;i<=13-k;i++)go([i],D.target.map(()=>0));return H;
}
const C3=bank(3);
for(const a of C3.values())for(const b of C3.values())if(C3.has(sum(D.target,neg(sum(a,b))).join()))throw Error("three triangles");
for(const k of [3,4]){
 const a=k===3?C3:bank(k),b=bank(9-k);
 for(const u of a.values())if(b.has(sum(D.target,neg(u)).join()))throw Error("cycle pair");
}
const L=[[0,9],[0,4,1,6,12,9],[0,10,2,11,9]];
let w=D.target.map(()=>0);
for(const U of L)for(let i=0;i<U.length-1;i++)w=sum(w,neg(E(U[i],U[i+1])));
if(w.join()!==target)throw Error("witness");
~~~
