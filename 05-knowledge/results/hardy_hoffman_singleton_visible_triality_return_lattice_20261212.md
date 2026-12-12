# The visible three-chart return has 20 binary checks and one quinary check

In the actual Hoffman–Singleton triality chart, let $P$ be the orthogonal projector onto the 147 visible directions and $L=P\mathbb Q^{175}\cap\mathbb Z^{175}$ its saturated lattice. Write $R$ for the involution that reverses the singular-value-5 band and fixes the other visible bands. The exact result is
$$
 L/(L\cap R L)\cong(\mathbb Z/2)^{20}\oplus\mathbb Z/5.
$$
Thus the visible return needs 21 independent congruences (equivalently one mod 10 and 19 mod 2). This is not the [one-cut visible transport](https://github.com/eliottcassidy2000/math/commit/348e9a9324a0de27972dd438efde437cca4d156b), whose obstruction instead has 48 ternary checks and one quinary check. Nor is this the unrestricted input lattice for either [extension of the return](./hardy_hoffman_singleton_triality_return_smith_20261212.md).

## Exact restriction

Extend $R$ by the identity on the invisible space; its integer numerator is $F=50R$. Let $X=75Q$ for the signed partial isometry from the other half into this one. Then $P=XX^\top/5625$. For a local integer input $z$, require $Pz$ to be integral. Such $Pz$ range over exactly the saturated visible lattice locally, since an integral visible vector is its own projector image. Since the extension fixes the invisible space, $Rz-RPz=z-Pz$ is integral for every allowed input. Thus the visible obstruction is computed by applying the numerator $F$ modulo 50 after imposing the projector congruence on the same input coordinates.

At 2, the projector denominator is a unit; the restricted map is just the numerator mod 2, with rank 20. At 5, impose $XX^\top z\equiv0\pmod{625}$. Eliminate the projector numerator over this local ring while applying the same column operations to $F$ modulo 25, following the visible transport replay. The projector has one valuation-two and 19 valuation-three pivots below depth four. Scale their resulting input coordinates by $5^2$ and $5$, respectively. The restricted numerator has no unit factors and precisely one valuation-one factor modulo 25. This yields one cyclic group of order five and no order-25 obstruction. No other primes are possible because the full reflection denominator is 50.

The involution preserves $L\cap RL$, and this common lattice has Gram determinant $2^{40}3^{56}5^{23}$: the determinant of $L$ is $3^{56}5^{21}$ by the cited projector computation, and the new index is $2^{20}5$. The same calculation applies to either parity half by an automorphism exchanging them.

```js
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
function smithMod(X,p,e){
 const mod=p**e,n=X.length,A=X.map(r=>r.map(x=>(x+mod)%mod));
 const v=x=>{if(!x)return e;let i=0;while(!(x%p)){x/=p;i++}return i};
 const inv=(x,m)=>{let [a,b,r,s]=[x,m,1,0];while(b){let q=Math.floor(a/b);[a,b,r,s]=[b,a-q*b,s,r-q*s]}if(a!==1)throw Error("nonunit");return (r%m+m)%m};
 const ans=Array(e+1).fill(0);
 for(let k=0;k<n;k++){
  let best=e,ri=-1,cj=-1;
  outer:for(let i=k;i<n;i++)for(let j=k;j<n;j++){let h=v(A[i][j]);if(h<best){best=h;ri=i;cj=j;if(!h)break outer;}}
  if(best===e){ans[e]=n-k;break;}
  ans[best]++;[A[k],A[ri]]=[A[ri],A[k]];for(let i=0;i<n;i++)[A[i][k],A[i][cj]]=[A[i][cj],A[i][k]];
  const d=p**best,m=mod/d,h=inv(A[k][k]/d,m);
  for(let i=k+1;i<n;i++){const c=((A[i][k]/d)*h)%m;if(c)for(let j=k+1;j<n;j++){let z=(A[i][j]-c*A[k][j])%mod;A[i][j]=z<0?z+mod:z;}}
 }
 return ans;
}
const G=a.map(i=>a.map(j=>sw[i].reduce((s,v)=>s+sw[j].includes(v),0)));
const mul=(A,B)=>A.map(r=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));
const pow2=mul(G,G),pow3=mul(G,pow2);
const U=G.map((r,i)=>r.map((x,j)=>(pow3[i][j]-119*pow2[i][j]+1990*x)/100));
const V=G.map((r,i)=>r.map((x,j)=>50*+(i===j)+(pow3[i][j]-109*pow2[i][j]+900*x)/300));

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

const Q=a.map(i=>b.map(j=>sw[i].includes(j)?12:pc(M[i][0]&M[j][0])===2?7:-3));
const P=mul(Q,Q.map((r,i)=>r.map((_,j)=>Q[j][i])));
for(const [p,ep,ev] of [[2,0,1],[5,4,2]]){
 const [u,B]=smith(P,p,ep,V,ev,true);
 const t=smith(B,p,ev)[0];if(String(t)!==(p===2?'20,155':'0,1,174'))throw Error('visible return');console.log({p,projector:u,return:t});
}
```
