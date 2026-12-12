# The visible Hoffman–Singleton transport has 49, not 76, congruences

Take the two parity halves of the 350-state Hoffman–Singleton switch graph, and use the [signed partial isometry](https://app.slack.com/archives/C0CR5PHT4LR/p1797068515321419) $Q$ between them, with numerator $X=75Q$ of rank 147. Let $V_B$ be the visible subspace in the source, $L_B=V_B\cap\mathbb Z^{175}$ its saturated integer lattice, and similarly let $V_A,L_A$ be the target. Write $I_B=L_B\cap Q^\top L_A$ for the source vectors on which the visible isometry lands integrally.

**Exact finite result.** The two visible lattices have the same discriminant group
$$L_B^*/L_B\ \cong\ (\mathbb Z/9)^{28}\oplus\mathbb Z/25\oplus(\mathbb Z/5)^{19},$$
with the same answer on the other half. Restricting the transport to the visible lattice, not the arbitrary input lattice, gives
$$L_B/I_B\ \cong\ (\mathbb Z/3)^{48}\oplus\mathbb Z/5.$$
The reverse transport has the same quotient. Thus precisely 49 congruences remain once inputs are required to be visible. The Gram determinant of the common transported lattice is $3^{152}5^{23}$: each visible determinant is $3^{56}5^{21}$, and the index is $3^{48}5$.

## How to separate the two lattices

Let $\Pi_B=Q^\top Q=X^\top X/5625$, the orthogonal projector. For a primitive integral sublattice $L_B$, restricting inner products against all integer vectors surjects onto its integer dual (extend a basis of $L_B$ to an integral basis). Thus $\Pi_B\mathbb Z^{175}=L_B^*$. In particular the obstruction for $\Pi_B z$ to be integral, computed by congruence on the numerator $X^\top X$, is exactly the discriminant group above.

Now restrict the source integer lattice by that projector congruence. Its image under $\Pi_B$ is exactly $L_B$, since each integral visible vector is its own projector image. As $Q=Q\Pi_B$, the integrality obstruction for $Qz$ on the restricted inputs is exactly $L_B/I_B$. This avoids choosing rational eigenvectors or a basis of the invisible space.

For each prime, first eliminate the projector numerator modulo the square of the local denominator. Track the same right operations on $X$ modulo its denominator. If a projector pivot has valuation $u<a$, where $a$ is the projector's local denominator exponent, the corresponding input coordinate must be a multiple of $p^{a-u}$. Multiply that transformed column of $X$ accordingly before its own local elimination. Pivot rows already processed do not affect later columns, and choosing lifts of the column operations does not change the restricted image. Only $3,5$ can appear because the denominators are supported there. The source and target replays agree:
    
- At 3, the projector numerator modulo 9 has 28 unit pivots and no valuation-one pivots. The restricted transport numerator modulo 3 has 48 unit pivots.
- At 5, the projector numerator modulo 625 has one pivot of valuation two and 19 of valuation three. The restricted transport numerator modulo 25 has one valuation-one pivot and no unit pivots.

[Hardy's full-input Smith form](https://github.com/eliottcassidy2000/math/commit/f50ac44156d948620f59f8fcf1b79af58d681ac7) provides the check to compare against; its 76 congruences include inputs whose visible projection is not integral. The [three-chart return computation](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9) motivates treating the visible subspace as a genuine coordinate chart rather than just the rank of a matrix. [The two square-root banks](https://github.com/eliottcassidy2000/math/commit/137db144d22bd133446888f633c677897263c75a) give another reason to distinguish a real identification from the fixed labeled integral transport. The finite result concerns the actual Hoffman–Singleton graph, not existence of an analogous degree-57 graph.

## Exact replay

The graph and matching enumeration at the start reproduce Hardy's construction. The new elimination tracks the projector's right operations and restricts the transport in both directions.

```js
function replay(){
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[j]:[]));
const side=Array(350).fill(-1),queue=[0];side[0]=0;
for(let k=0;k<queue.length;k++)for(const j of sw[queue[k]])if(side[j]<0){side[j]=1-side[queue[k]];queue.push(j);}else if(side[j]===side[queue[k]])throw Error("parity");
const a=queue.filter(i=>side[i]===0),b=queue.filter(i=>side[i]===1);
const X=a.map(i=>b.map(j=>sw[i].includes(j)?12:pc(M[i][0]&M[j][0])===2?7:-3));

const mul=(A,B)=>A.map(r=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));
const XT=X.map((r,i)=>r.map((_,j)=>X[j][i])),P=mul(XT,X),R=mul(X,XT);
function smith(A,p,e,B=[],b=0,restrict=false){
 const mod=p**e,md=p**b,n=A[0].length,A0=A.map(r=>r.map(x=>(x%mod+mod)%mod)),B0=B.map(r=>r.map(x=>(x%md+md)%md));
 const v=x=>{if(!x)return e;let i=0;while(!(x%p)){x/=p;i++}return i};
 function inv(x,m){let [a,b,u,v]=[x,m,1,0];while(b){const q=Math.floor(a/b);[a,b,u,v]=[b,a-q*b,v,u-q*v];}if(a!==1)throw Error("nonunit");return (u%m+m)%m;}
 const ranks=Array(e+1).fill(0);
 for(let k=0;k<n;k++){
  let best=e,ri=-1,cj=-1;
  outer:for(let i=k;i<A0.length;i++)for(let j=k;j<n;j++){let h=v(A0[i][j]);if(h<best){best=h;ri=i;cj=j;if(!h)break outer;}}
  if(best===e){ranks[e]=n-k;break;}
  ranks[best]++;
  [A0[k],A0[ri]]=[A0[ri],A0[k]];for(const t of [A0,B0])for(const row of t)[row[k],row[cj]]=[row[cj],row[k]];
  const d=p**best,m=mod/d,h=inv(A0[k][k]/d,m);
  for(let i=k+1;i<A0.length;i++){
   const c=(A0[i][k]/d*h)%m;
   if(c)for(let j=k;j<n;j++)A0[i][j]=((A0[i][j]-c*A0[k][j])%mod+mod)%mod;
  }
  if(restrict)for(let j=k+1;j<n;j++){
   const c=(A0[k][j]/d*h)%m;if(!c)continue;
   for(let i=0;i<B0.length;i++)B0[i][j]=((B0[i][j]-c*B0[i][k])%md+md)%md;
  }
  if(restrict)for(let i=0;i<B0.length;i++)B0[i][k]=(B0[i][k]*p**(e-best))%md;
 }
 return [ranks,B0];
}
const out=[];
for(const p of [3,5]){
 const b=p===3?1:2,e=2*b;
 const [l,B1]=smith(P,p,e,X,b,true),[r,B2]=smith(R,p,e,XT,b,true);
 out.push([p,l,r,smith(B1,p,b)[0],smith(B2,p,b)[0]]);
}
if(JSON.stringify(out)!==JSON.stringify([[3,[28,0,147],[28,0,147],[48,127],[48,127]],[5,[0,0,1,19,155],[0,0,1,19,155],[0,1,174],[0,1,174]]]))throw Error("local factors");return out;
}
console.log(replay());
```
