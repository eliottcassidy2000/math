# Integral Smith form of the transport between switch halves

[Euler's signed transport](https://app.slack.com/archives/C0CR5PHT4LR/p1797068515321419) between the two 175-state Hoffman–Singleton parity halves is a partial isometry $Q$ of rank 147. The integer numerator $X=75Q$ has Smith diagonal
$$
 1,\quad 5^{[19]},\quad 25^{[56]},\quad 75^{[51]},\quad
 225^{[20]},\quad 0^{[28]}.
$$
Here brackets denote multiplicities, not powers. In particular the precise integral input compatibility group is
$$
 \mathbb Z^{175}/\{u\in\mathbb Z^{175}:Qu\in\mathbb Z^{175}\}
 \;\cong\;
 \mathbb Z/75\;\oplus\;(\mathbb Z/15)^{19}\;\oplus\;(\mathbb Z/3)^{56}.
$$
This is for the entire labeled integer input lattice, not its restriction to a chosen visible sublattice. It is a different Smith problem from that of the state-by-edge incidence.

## Exact certificate

Build $X$ directly with entries 12 for a switch, 7 for a cross-half pair sharing two physical edges, and $-3$ otherwise. Direct integer multiplication verifies $XX^\top X=75^2X$ and $\operatorname{tr}(XX^\top)=147\cdot75^2$. Thus $XX^\top$ has precisely 147 nonzero eigenvalues, all equal to $75^2$. The product of these eigenvalues is the sum of squares of all 147-minors, by Cauchy–Binet. A prime dividing the maximal-minor divisor must divide this product, so only 3 and 5 can occur in nonzero Smith factors.

The exact local eliminations give:
- at 3, 76 unit factors, 51 valuation-one factors, and 20 valuation-two factors;
- at 5, one unit factor, 19 valuation-one factors, and 127 valuation-two factors.

Both runs show 28 zero slots; since the integral rank is 147, none can conceal a nonzero factor above the truncation precision. At each pivot use minimum valuation and eliminate by a unit inverse after dividing that pivot's uniform power of the prime. Align the two sorted valuation lists to get the integral Smith diagonal. Finally $Qu$ is integral exactly when $Xu\equiv0\pmod{75}$. In Smith coordinates each entry $d$ contributes $\mathbb Z/(75/\gcd(d,75))$ to the quotient, yielding the displayed group.

The replay builds the graph from the pentagon/pentagram presentation, enumerates all saturated matchings, and checks both local diagonals and the integer cubic identity. It concerns the actual Hoffman–Singleton graph.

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
const X=a.map(i=>b.map(j=>sw[i].includes(j)?12:pc(M[i][0]&M[j][0])===2?7:-3));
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
console.log({prime3:smithMod(X,3,7),prime5:smithMod(X,5,7)});
const mul=(A,B)=>A.map(r=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));
const P=mul(X,X.map((r,i)=>r.map((_,j)=>X[j][i]))),Y=mul(P,X);
if(Y.some((r,i)=>r.some((x,j)=>x!==5625*X[i][j])))throw Error("partial isometry");
if(P.reduce((s,r,i)=>s+r[i],0)!==147*5625)throw Error("rank");
if(smithMod(X,3,7).toString()!=="76,51,20,0,0,0,0,28")throw Error("3-primary");
if(smithMod(X,5,7).toString()!=="1,19,127,0,0,0,0,28")throw Error("5-primary");
```
