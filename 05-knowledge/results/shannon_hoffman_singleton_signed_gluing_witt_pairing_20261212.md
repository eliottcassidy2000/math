# The pairing on the 1728 ternary Hoffman–Singleton transport digits

For the [signed cycle splitting](https://github.com/eliottcassidy2000/math/commit/2ac54f0e5fc71864094bdc354141b92c407dc5dc), the finite quotient is \(G\simeq(\mathbb Z/3)^{1728}\). The metric transport representatives have an exact pairing on this group. Over \(\mathbb F_3\), after taking the numerator of the pairing with denominator 3, its form is
\[
 0^{21}\ \perp\ H^{853}\ \perp\ \langle-1\rangle ,
\]
where \(0^{21}\) is the radical and \(H\) is a hyperbolic plane. In particular at most **874 ternary directions** can be adjoined to the integral orthogonal transport lattice while preserving integrality of every mutual pairing. That maximum is attained, by the radical and one isotropic line in each hyperbolic plane.

This is the signed-edge transport group and its pairing, not the quite different [discriminant of the vertex incidence span](https://github.com/eliottcassidy2000/math/commit/a4374425fb2ddb0ae1d510cffd2f978a4d5c5e60).

## The missing 22 potential directions have rank one

In the 1750-dimensional face-coordinate space, let \(A\) denote the annihilator of \(G\). The earlier signed gluing proof identifies \(A\) with unsigned vertex-null potentials mod 3 modulo the common constant. The representative face coordinate can be taken, up to a single common sign, as \(p(v)-p(u)\) on the state-to-state switch of that triangle: the signed-path legs have the same value mod 3. Its dot product on two potentials is therefore exactly the quadratic bilinear form of the ordinary bipartite switch-graph Laplacian, evaluated on their state-coordinate restrictions.

Use [the rational physical-mode description](https://app.slack.com/archives/C0CR5PHT4LR/p1797068668419639). A physical \(-3\) eigenvector gives state value \(m_x(u)\), the sum on the endpoints of the induced matching, and edge-chart value \(-5e_x\), where \(e_x\) is the endpoint sum on the retained edge. On a triangle the sum of the two state values equals \(5e_x\). Each state's ten switches retain its ten matching edges once apiece (checked by the replay), whose endpoint sums add to \(m_x(u)\). Summing over the switches gives
\[
 (\text{switch adjacency})m_x=-5m_x.
\]
Thus the switch Laplacian acts on the physical modes by 15. They have zero mean in each state chart: the two chart-sum equations for an eigenvector of eigenvalue \(-5\) on a 10-regular bipartite graph force both sums zero. Since each chart has size 175, a unit at 3, subtracting chart means splits the constant and physical pieces over \(\mathbb Z_{(3)}\), even when other primes have mixed glue. The vertex incidence has rank 502 both rationally and mod 3, so its integral local kernel reduces onto the full mod-three kernel. These facts justify carrying the physical modes into the calculation mod 3 without a loss of dimension.

On the 21 physical directions the switch pairing is zero mod 3, and they pair trivially with chart constants. The two chart contrasts, after removing constant potentials, give a constant face vector. Its norm is \(1750=1\bmod3\), so \(A\) has rank one, with a 21-dimensional radical.

## The form on transport, and maximal integral extension

The ambient dot form on \(\mathbb F_3^{1750}\) is nondegenerate of discriminant one. Split off the norm-one constant line, and choose hyperbolic partners for the remaining 21-dimensional totally isotropic part of \(A\). Its orthogonal complement quotient has dimension \(1750-1-42=1707\) and determinant \((-1)^{21}=-1\) in square classes. Over \(\mathbb F_3\) this is \(H^{853}\perp\langle1\rangle\). The radical of \(G=A^\perp\) is the same 21-dimensional part. For the actual *transport* metric the discriminant pairing is the **negative** of the face dot form divided by 3: the original integral pairing is the sum of the orthogonal transport and face pairings. Multiplying by \(-1\) preserves the hyperbolic planes and changes the final line to \(\langle-1\rangle\).

If \(L\) is the integral orthogonal transport lattice, every additive extension inside the projected cycle lattice corresponds to a subgroup of \(G\); its pairing is integral exactly when that subgroup is totally isotropic. The maximum index is therefore \(3^{874}\). Using \(\mathrm{disc}(L)=3^{1706}\mathrm{disc}(Z)\) from the signed gluing proof, such a maximal-index extension has discriminant \(3^{-42}\mathrm{disc}(Z)\). These are exact finite pairing statements; no arithmetic surface or positivity theorem is assumed.

## Exact independent rank replay

The code rebuilds the switch via the matching enumeration, confirms retention of every edge once per state, solves the 525-coordinate constraint mod 3, and checks the induced face pairing has rank one.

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

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const F=[], used=S.map(()=>new Set());
for(let i=0;i<350;i++)if(par[i]===0)for(let j=0;j<350;j++)if(par[j]===1&&pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 const e=I.get(em[i]&em[j]);F.push([i,j,350+e]);used[i].add(e);used[j].add(e);
}
if(F.length!==1750||used.some((t,i)=>t.size!==10||S[i].some(e=>!t.has(e))))throw Error("switch labels");
function rref(A,n){
 const piv=[];let s=0;
 for(let j=0;j<n;j++){
  let k=s;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;
  [A[s],A[k]]=[A[k],A[s]];
  if(A[s][j]===2)for(let x=j;x<n;x++)A[s][x]=A[s][x]*2%3;
  for(let i=0;i<A.length;i++)if(i!==s&&A[i][j]){
   const m=A[i][j];for(let x=j;x<n;x++)A[i][x]=(A[i][x]+6-m*A[s][x])%3;
  }
  piv.push(j);s++;
 }return piv;
}
const C=F.map(f=>{let r=new Uint8Array(525);for(const i of f)r[i]=1;return r;});
const P=rref(C,525), N=[];
for(let j=0;j<525;j++)if(!P.includes(j)){
 const x=new Uint8Array(525);x[j]=1;P.forEach((v,i)=>x[v]=(3-C[i][j])%3);N.push(x);
}
const G=N.map(x=>Uint8Array.from(F.map(([u,v])=>(x[u]-x[v]+3)%3)));
const Q=G.map(x=>Uint8Array.from(G.map(y=>x.reduce((s,a,i)=>s+a*y[i],0)%3)));
const rank=rref(Q,23).length;
if(P.length!==502||rank!==1)throw Error([P.length,rank]);
console.log(F.length,P.length,G.length,rank);
```
