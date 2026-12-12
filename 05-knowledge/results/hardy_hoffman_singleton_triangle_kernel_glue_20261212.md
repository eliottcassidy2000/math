# Exact integral glue between the two kinds of triangle-kernel modes

The 23 rational balance directions for the Hoffman–Singleton three-chart triangle incidence split orthogonally into 21 physical modes and two chart constants. The split is not integral. Let $K$ be the saturated integer kernel of the transpose triangle incidence, $E_\mathbb Z$ the saturated physical $-3$ adjacency eigenspace on 50 vertices, and $F$ the map using endpoint sums on each state and minus five times endpoint sums on each edge. Let $A_2$ denote integral triples of chart constants summing to zero (each repeated on its 175 rows). Then
$$
 K/\bigl(F(E_\mathbb Z)\oplus A_2\bigr)
 \cong\mathbb Z/2\oplus\mathbb Z/25\oplus(\mathbb Z/5)^{20}.
$$
The fractional chart constants read just $(\mathbb Z/5)^2$ of this glue. The fractional physical coordinates alone distinguish every glue class. Neither statement contradicts the torsion-free signed sum of actual triangles: this is about splitting the **orthogonal kernel**, not the triangle span.

## Exact basis-free restriction

Use [the physical-mode and chart-constant projector](https://github.com/eliottcassidy2000/math/commit/7da9a9909cb5d228cc61ff7b1183309b9ca8bb6e) onto $K_\mathbb Q$, and denote it by $P$. That calculation gives denominator dividing 105000 for the displayed projector formula. On the physical eigenspace $F^\top F=300I$. Thus for $z\in K$ its orthogonal coordinates are
$$
 x=\frac1{300}P_{-3}F^\top z,\qquad
 c_i=\frac{\sum_{\text{chart }i} z-\tfrac13\sum_{\rm all} z}{175}.
$$
These same formulas annihilate $K_\mathbb Q^\perp$ on arbitrary inputs. The centering term is needed before applying them to general integer input. Clearing 105000 in both formulas gives a 53-row map $B$ whose first 50 rows use $7(20I-10H+J)F^\top$ (with $H$ the physical adjacency), and whose chart rows have entries $200(3\,1_{\rm same\ chart}-1)$.

To restrict the input, impose that $Pz$ is integral; these projections range over exactly $K$. Apply the same local column operations from the projector elimination to the numerator $B$, then scale the constrained input columns, as in the [visible-lattice restriction method](https://github.com/eliottcassidy2000/math/commit/348e9a9324a0de27972dd438efde437cca4d156b). Reduce the resulting map modulo 105000. Its image is the displayed glue group: it records $(x,c)$ modulo integral coordinates, so its kernel is exactly the unsplit-sublattice direct sum. The prime data for that image are one order-two factor, no ternary or septenary factors, and one order-25 plus twenty order-five factors. Keeping just the last three rows yields two order-five factors. Conversely if $x$ is integral, then $F x$ is integral and $z-F x$ has integral repeated constants, proving that the physical fractions alone are injective on the glue.

For an independent order check, the physical projector numerator $(20I-10H+J)$ mod 50 gives discriminant $2\cdot5^{21}$ for $E_\mathbb Z$. The direct-sum lattice then has determinant $(300^{21})(2\cdot5^{21})(3\cdot175^2)=2^{43}3^{22}5^{67}7^2$, while the cited kernel discriminant has order $2^{41}3^{22}5^{23}7^2$. Their ratio is the square of $2\cdot5^{22}$, exactly the order of the claimed glue group.

## Exact replay

The adjacency, triangle enumeration and kernel projector follow the linked projector replay. The added elimination computes the joint 53-row output and its chart-only part on the correctly restricted integer input. This is a result about the actual Hoffman–Singleton chart.

```js

const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a);}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
 for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5);
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];
function walk(P,Q){if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const em=S.map(R=>R.reduce((s,i)=>s|bits[i],0n)),Y=S.map(R=>R.flatMap(i=>E[i]));
const vm=Y.map(R=>R.reduce((s,i)=>s|(1n<<BigInt(i)),0n));
const C=[],par=Array(350).fill(-1),Q=[0];par[0]=0;
for(const i of Q)for(let j=0;j<350;j++)if(pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 if(i<j)C.push([i,j,350+I.get(em[i]&em[j])]);
 if(par[j]<0){par[j]=1-par[i];Q.push(j);}
 if(par[i]===par[j])throw Error('parity');
}
if(S.length!==350||C.length!==1750||Q.length!==350)throw Error('chart size');
const M=[...Y,...E],c=M.map((_,i)=>i<350?1:-5),part=[...par,...E.map(()=>2)];
for(let p=0;p<3;p++)for(let i=0;i<50;i++){
 let v=0;for(let j=0;j<M.length;j++)if(part[j]===p&&M[j].includes(i))v+=c[j];
 if(v!==[70,70,-35][p])throw Error('chart sums');
}
for(let i=0;i<50;i++)for(let j=0;j<50;j++){
 let v=0;for(let k=0;k<350;k++)if(Y[k].includes(i)&&Y[k].includes(j))v++;
 if(v!==(i===j?140:H[i].includes(j)?20:60))throw Error('endpoint Gram');
}
const adj=H.map(R=>Array.from({length:50},(_,i)=>+(R.includes(i))));
const PP=M.map((R,i)=>Array.from({length:50},(_,j)=>c[i]*R.reduce((v,k)=>v+20*+(j===k)-10*adj[j][k]+1,0)));
const N=PP.map((R,i)=>M.map((Q,j)=>7*c[j]*Q.reduce((s,k)=>s+R[k],0)+200*(3*+(part[i]===part[j])-1)));
for(const [i,j,k] of C)for(let z=0;z<525;z++)if(N[i][z]+N[j][z]+N[k][z])throw Error('not in kernel');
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


const B=Array.from({length:50},(_,i)=>PP.map(r=>7*r[i])).concat(Array.from({length:3},(_,i)=>part.map(j=>200*(3*+(i===j)-1))));
const facts=[];
for(const [p,e] of [[2,3],[3,1],[5,4],[7,1]]){
 const [q,A]=smith(N,p,e,B,e,true);
 const s=smith(A,p,e)[0];facts.push([p,e,q,s]);
}
if(JSON.stringify(facts)!==JSON.stringify([[2,3,[0,20,1,504],[0,0,1,524]],[3,1,[22,503],[0,525]],[5,4,[0,0,2,19,504],[0,0,1,20,504]],[7,1,[2,523],[0,525]]]))throw Error('joint gluing');
console.log(facts);
const Fsmall=adj.map((r,i)=>r.map((v,j)=>20*+(i===j)-10*v+1));
for(const [p,e] of [[2,1],[5,2]])if(String(smith(Fsmall,p,e)[0])!==(p===2?'1,49':'1,19,30'))throw Error('physical lattice');
for(const [p,e] of [[2,3],[3,1],[5,4],[7,1]]){
 const [u,A]=smith(N,p,e,B,e,true);
 const s=smith(A.slice(50),p,e)[0];
 const expect=({2:'0,0,0,525',3:'0,525',5:'0,0,0,2,523',7:'0,525'})[p];
 if(String(s)!==expect)throw Error('chart fraction');
}
```
