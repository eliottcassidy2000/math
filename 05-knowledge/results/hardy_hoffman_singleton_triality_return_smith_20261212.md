# The integral three-chart return depends on what is done to the invisible modes

In the [Hoffman–Singleton three-chart triality](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9), the normalized return is $+1$ on the bands of singular value 10 and 3, and $-1$ on the band of value 5. There are 28 invisible directions.

Two canonical extensions of this return to the whole 175-dimensional chart give different integral answers:

| Return convention | Least denominator | Integer-input obstruction group |
| --- | ---: | --- |
| $U$ kills the invisible modes | 90 | $(\mathbb Z/90)^{20}\oplus\mathbb Z/45\oplus(\mathbb Z/9)^7$ |
| $V$ fixes the invisible modes | 50 | $\mathbb Z/50\oplus(\mathbb Z/10)^{19}$ |

An obstruction group here is the quotient of all integer inputs by those sent to integer outputs. In particular the ternary obstruction disappears for the full orthogonal reflection $V$, although the two maps coincide on the visible rational subspace. These are not Smith forms of any of the three unnormalized incidence matrices or of the full tripartite adjacency.

## Polynomial and Smith certificates

Let $G$ be the square Gram of the physical switch cut on one chart. Its eigenvalues are $0,9,25,100$, with multiplicities $28,125,21,1$. Interpolate on these four values:
$$
 U=\frac{G^3-119G^2+1990G}{9000},\qquad
 V=I+\frac{G^3-109G^2+900G}{15000}.
$$
The first has eigenvalues $0,1,-1,1$, the second $1,1,-1,1$. Computing integer entries shows that $90U$ uses $-12,-2,5,54$, and $50V$ uses $-2,3,38$. Each set has gcd one, proving the least denominators.

Exact local elimination yields nonzero Smith factors (each exponent bracket is a multiplicity):
$$
 \operatorname{SNF}(90U):\quad 1^{[20]},\ 2,\ 10^{[7]},\ 90^{[99]},\ 180^{[20]},
 \qquad 28\text{ zeros};
$$
$$
 \operatorname{SNF}(50V):\quad 1,\ 5^{[19]},\ 50^{[135]},\ 500^{[19]},\ 2500.
$$
For $90U$, Cauchy–Binet excludes other primes because the product of nonzero eigenvalues of $(90U)^2$ is $90^{294}$. For $50V$ the determinant has magnitude $50^{175}$. Applying the divisibility test $d x\equiv0\pmod D$ on each Smith coordinate for denominator $D$ gives the two obstruction groups.

The calculation starts from the actual Hoffman–Singleton graph and the exact parity-halved switch adjacency. The holonomy signs are from the linked triality theorem. No hypothesis about a degree-57 Moore graph is used.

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
const assert=(x,y)=>{if(String(x)!==String(y))throw Error([x,y]);};
assert([...new Set(U.flat())].sort((a,b)=>a-b),[-12,-2,5,54]);
assert([...new Set(V.flat())].sort((a,b)=>a-b),[-2,3,38]);
for(const [a,p,s] of [[U,2,[20,107,20,0,0,0,28]],[U,3,[28,0,119,0,0,0,28]],[U,5,[21,126,0,0,0,0,28]],[V,2,[20,135,20,0,0,0,0]],[V,5,[1,19,135,19,1,0,0]]])assert(smithMod(a,p,6),s);
```
