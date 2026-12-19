# The full Rule 126 column-transport tradeoff is a shortest-path problem

The [number of moves](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md), the [total distance](https://github.com/eliottcassidy2000/math/blob/d69954bb2f6ce73d18a81ffd96750cb628eea3ca/research/rule126-crossing-panel-distance-optimal-transport.md), and the [longest move](https://github.com/eliottcassidy2000/math/blob/5810ee9f2d15cf13aca4f2711512b29d25a96466/research/rule126-column-transport-bottleneck-versus-move-count.md) are different objectives. This gives the entire finite tradeoff: at every prescribed longest-move cap \(d\), the exact smallest number of triples that must move follows from one sparse shortest-path computation. A realizing bijection can always be chosen to attain the unconstrained minimum total distance as well.

## Sharp interval constraints on retained triples

Let \(a_i,b_i\) be the crossing and panel masses in column \(i=0,\dots,n-1\), and write \(A(k),B(k)\) for their prefix sums over the first \(k\) columns. The Rule 126 prefix theorem says \(A(k)\ge B(k)\); the argument works for any two equally large integer profiles with this property. Choose intended stationary counts \(m_i\) between 0 and \(\min(a_i,b_i)\), with prefixes \(S(k)\). After using those stationary pairs, the residual crossing and target prefixes are \(A-S\) and \(B-S\). The first still dominates the second, so sorted matching of the residuals moves only rightward. This match has displacement at most \(d\) exactly when every residual source prefix can fit into its \(d\)-expanded target prefix. In formulas, putting \(l=\min(n,k+d)\),
\[
  S(l)-S(k)\le B(l)-A(k).
\]
Necessity holds even if the match is allowed to move some triples left, since any target for a source before cut \(k\) is before cut \(l\). Sufficiency follows from the ordered matching. Thus if any right-hand side is negative, not even the unconstrained stationary counts \(m_i=0\) can meet the cap. Otherwise these inequalities and the individual capacities are exact. If ordered matching adds a stationary pair beyond the proposed counts, those larger counts also satisfy the same inequalities, so an optimizer cannot lose anything through this relaxation.

## The shortest-path certificate

Use cut positions \(0,\dots,n\) as vertices. From \(k\) put an arc to \(k+1\) of weight \(\min(a_k,b_k)\), its reverse of weight zero, and the arc from \(k\) to \(l\) of weight \(B(l)-A(k)\) for the displacement cap. These are exactly the difference constraints for \(S\). Every path from 0 to \(n\) bounds \(S(n)\) above by its weight. Conversely all shortest-path distances from 0 obey the difference constraints by the triangle inequality. They are integral and give a feasible stationary vector by consecutive differences. Thus the exact maximum stationary count is the shortest-path distance to \(n\), and the exact minimum number moved is the total mass minus that distance. The graph has linearly many arcs. Ordered residual matching is rightward and therefore achieves the signed displacement lower bound for total distance.

For width 8, the complete sequence of minimum numbers moved at caps \(1,2,3\) is \(12,8,6\). At width 32, the first feasible cap is 5; the counts for caps 5 through 11 are \(137,118,104,102,96,90,86\). Larger caps leave the last entry unchanged. This fills the gap between the two endpoint objectives, rather than comparing only their optima.

The replay exhausts stationary choices for 2,304 small one-sided integer-profile/cap settings, and computes the actual Rule 126 frontier through width 128 using the marked reader from the signed-load proof. This is for the public Rule 126 comparison, not a result about Rule 30.

```js
const S=[null], E=[], keys=new Map([["_",0]]);
function id(t){const k=t.join(",");if(!keys.has(k)){keys.set(k,S.length);S.push(t);}return keys.get(k);}
for(let i=0;i<S.length;i++){
 const row=[];E.push(row);
 const [xp,up,ep,yp,C,D]=S[i]??[0,0,0,0,0,0];
 for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
  const z=up-e+D,y=z&1,G=xp^x;
  if(S[i]&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;
  row.push([x,id([x,u,e,y,(C+x+e)>>1,(z-y)/2])]);
 }
}
const cross=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s,g=x^1,z=u+D;
 return BigInt(!(C||z<0||u&&g!==0||e&&g!==1||y&&g!==(1^z)));
});
const panel=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s;return BigInt(u+D===0&&(!(u||e||y)||x===1));
});

function frontier(a,b,d){
 const n=a.length, A=[0],B=[0], seen=[];
 for(let i=0;i<n;i++){A.push(A.at(-1)+a[i]);B.push(B.at(-1)+b[i]);if(A.at(-1)<B.at(-1))throw Error("one sided");}
 if(A[n]!==B[n])throw Error("totals");
 for(let k=0;k<n;k++)if(B[Math.min(n,k+d)]<A[k])return null;
 let D=Array(n+1).fill(Infinity);D[0]=0;
 for(let j=0;j<=n;j++){
  let k=-1;for(let i=0;i<=n;i++)if(!seen[i]&&(k<0||D[i]<D[k]))k=i;
  if(k===n)break;
  seen[k]=true;
  const l=Math.min(n,k+d);
  for(const [i,x] of [[k+1,Math.min(a[k],b[k])],[l,B[l]-A[k]],...(k?[[k-1,0]]:[])])D[i]=Math.min(D[i],D[k]+x);
 }
 return A[n]-D[n];
}
function exhaustive(a,b,d){
 const n=a.length,A=[0],B=[0];
 a.forEach((x,i)=>{A.push(A.at(-1)+x);B.push(B.at(-1)+b[i]);});
 let best=-1;
 function f(s,i){
  if(i===n){
   for(let j=0;j<=n;j++){
    const k=Math.min(n,j+d);
    if(A[j]-s[j]>B[k]-s[k]||B[j]-s[j]>A[k]-s[k])return;
   }
   best=Math.max(best,s[n]);return;
  }
  for(let j=0;j<=Math.min(a[i],b[i]);j++)f(s.concat(s.at(-1)+j),i+1);
 }f([0],0);return best<0?null:A[n]-best;
}
let checks=0;
for(let n=2;n<=4;n++){
 const M=Array.from({length:3**n},(_,v)=>Array.from({length:n},(_,i)=>Math.floor(v/3**i)%3));
 for(const a of M)for(const b of M){
  let h=0;if(a.some((x,i)=>(h+=x-b[i])<0)||h)continue;
  for(let d=0;d<n;d++){
   if(frontier(a,b,d)!==exhaustive(a,b,d))throw Error([a,b,d]);checks++;
  }
 }
}
const T=(v,b)=>E.map(r=>r.reduce((z,[x,j])=>z+(b===x?v[j]:0n),0n));
let C=[cross],P=[panel];
for(let k=1;k<=7;k++){
 C=C.flatMap(v=>[T(v,0),T(v,1)]);P=P.flatMap(v=>[T(v,0),T(v,1)]);
 const a=C.map(x=>Number(x[0])),b=P.map(x=>Number(x[0])),n=a.length,F=[];
 for(let d=0;d<n;d++)if(d===0||frontier(a,b,d)!==frontier(a,b,d-1))F.push([d,frontier(a,b,d)]);
 console.log(n,F);
}
console.log(checks);
```
