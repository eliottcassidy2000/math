# Integer coherence across the three Hoffman–Singleton switch charts

Let A and B be the two halves of switch states and C the chart of physical edges. Start with the saturated visible integer lattice $L_A$ in A. Use the polar normalization of each cut to transport vectors isometrically on the visible subspace, with orientations
$$T_B:A\to B,\qquad T_C:A\to C,\qquad T_{CB}:A\to B\to C.$$

**Exact result.** Integral passage along A to B to C has obstruction group
$$
(\mathbb Z/2)^{20}\oplus(\mathbb Z/3)^{76}\oplus(\mathbb Z/5)^2
$$
on $L_A$. Requiring the direct A to C comparison **and** the return A to B to C to A to be integral adds no extra conditions. The same subgroup results from requiring just the two direct transports $T_B$ and $T_C$ to be integral.

This gives a concrete local three-chart integral test. It is about the actual Hoffman–Singleton switch construction, not a degree-57 construction or an absolute shtuka.

## Four tests and their joint restrictions

Write $\Pi_A$ for the visible projector in A, and $P_5$ for the projector onto its singular band at 5. The [negative return on that band](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9) means the cyclic return is $\Pi_A-2P_5$. On $L_A$ its extra restriction is exactly the integrality of $2P_5z$.

The table gives the multiplicities of elementary cyclic factors in the corresponding obstruction quotient of $L_A$ (all other prime powers are absent).

| Integral outputs required | order 2 | order 3 | order 5 |
|:--|--:|--:|--:|
| $T_B$ | 20 | 48 | 1 |
| $T_C$ | 20 | 48 | 1 |
| $T_{CB}$ | 0 | 48 | 1 |
| $2P_5$ | 20 | 0 | 1 |
| $T_B,T_{CB}$ | 20 | 76 | 2 |
| $T_B,T_C$ | 20 | 76 | 2 |
| All four | 20 | 76 | 2 |

The last subgroup is contained in each of the two penultimate subgroups. Their finite indices in $L_A$ agree, so the subgroups themselves are equal. In particular, the nontrivial real return sign does not force a further integer condition after the first two charts have been made coherent.

## Exact certificate

For a state-to-edge incidence cut $N$, write $G=NN^\top$. Its three nonzero eigenvalues are $100,25,9$. The normalized cut is $f(G)N$, where $f$ is the quadratic with values $1/10,1/5,1/3$ at those eigenvalues. Use the same quadratic normalization for the switch cut. This is its **polar** map, not the [signed three-entry alignment map](https://app.slack.com/archives/C0CR5PHT4LR/p1797068515321419): the two differ on the band at 5. The signed map is used only for the common visible projector. The direct A to B polar map, the A to C edge map, and the route through B have least denominators 150, 150, and 75 respectively. Form the direct edge transports and their composition through B with rational arithmetic. The code also verifies entrywise that the loop is $\Pi_A-2P_5$, not just that its eigenvalue counts agree.

To compute on the visible lattice, use the projection restriction from [the two-chart lattice calculation](https://github.com/eliottcassidy2000/math/commit/348e9a9324a0de27972dd438efde437cca4d156b). First impose $\Pi_Az\in\mathbb Z^{175}$ as a congruence on arbitrary integer $z$. Track the column operations on the numerator of each required map, stacked and scaled to the same local prime-power denominator. Then compute the modular Smith factors on that restricted input lattice. Its projection is exactly $L_A$, which the maps factor through, so the quotients tested are the required ones. The [full-input return Smith forms](https://github.com/eliottcassidy2000/math/commit/569ae21e32dd5c3ec2a01a1b010ffa18ad4369da) are a different question; this calculation restricts the input and tests several outputs at once.

The replay computes the 24 rows of local data, including the joint tests and a redundant all-direct-plus-return check.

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

const N=a.map(i=>Array.from({length:175},(_,j)=>+(!!(M[i][0]&bits[j]))));
const O=b.map(i=>Array.from({length:175},(_,j)=>+(!!(M[i][0]&bits[j]))));
const T=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const Id=Array.from({length:175},(_,i)=>Array.from({length:175},(_,j)=>+(i===j)));
const norm=(A,d)=>{const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);let g=d;for(const r of A)for(const x of r)g=gcd(g,x);return [A.map(r=>r.map(x=>x/g)),d/g];};
const add=(A,B,k=1)=>A.map((r,i)=>r.map((x,j)=>x+k*B[i][j]));
const sc=(A,k)=>A.map(r=>r.map(x=>k*x));
function pol(N){
 const G=mul(N,T(N)),G2=mul(G,G),G3=mul(G2,G);
 const P5=norm(add(add(G3,G2,-109),G,900),-30000);
 // f(G) defined on eigenvalues 100,25,9; use exact Lagrange denominators
 const d=[68250,-6000,4368];const L=5460000;
 if(d.some(x=>L%x))throw Error("lcm");
 let F=sc(Id,0);
 for(let k=0;k<3;k++){const [l,h]=[100,25,9].filter((_,i)=>i!==k);F=add(F,add(add(G2,G,-(l+h)),Id,l*h),L/d[k]);}
 return [norm(mul(F,N),L),P5];
}
const [QAC,PA5]=pol(N),[QBC,PB5]=pol(O);
const negA=norm(sc(PA5[0],2),PA5[1]);
const Sw=a.map(i=>b.map(j=>+sw[i].includes(j)));const [QAB]=pol(Sw);
const QCA=norm(T(QAC[0]),QAC[1]),QBA=[T(QAB[0]),QAB[1]];
const via=norm(mul(T(QBC[0]),QBA[0]),QBC[1]*QBA[1]);

const cases=[[QBA],[QCA],[via],[negA],[QBA,via],[QBA,QCA],[QBA,via,negA],[QBA,QCA,via,negA]];
const out=[];for(const p of [2,3,5]){
 const val=(n)=>{let j=0;while(n%p===0){n/=p;j++;}return j;};
 for (let i=0;i<cases.length;i++){
  const maps=cases[i],b=Math.max(...maps.map(x=>val(x[1]))),e=val(5625);
  if(!b){out.push([p,i,[]]);continue;}
  const N=maps.flatMap(([A,d])=>sc(A,p**(b-val(d))));
  const B=smith(R,p,e,N,b,true)[1];out.push([p,i,smith(B,p,b)[0].slice(0,b)]);
 }
}
const Qloop=mul(QAC[0],via[0]),lDen=QAC[1]*via[1];
for(let i=0;i<175;i++)for(let j=0;j<175;j++){
 if(Qloop[i][j]*5625*negA[1]!==lDen*(R[i][j]*negA[1]-5625*negA[0][i][j]))throw Error("return");
}
if(JSON.stringify(out)!=="[[2,0,[20]],[2,1,[20]],[2,2,[]],[2,3,[20]],[2,4,[20]],[2,5,[20]],[2,6,[20]],[2,7,[20]],[3,0,[48]],[3,1,[48]],[3,2,[48]],[3,3,[]],[3,4,[76]],[3,5,[76]],[3,6,[76]],[3,7,[76]],[5,0,[0,1]],[5,1,[0,1]],[5,2,[0,1]],[5,3,[0,1]],[5,4,[0,2]],[5,5,[0,2]],[5,6,[0,2]],[5,7,[0,2]]]")throw Error("Smith");
return {out,denoms:[QAB[1],QCA[1],via[1],negA[1]]};
}
console.log(replay());
```
