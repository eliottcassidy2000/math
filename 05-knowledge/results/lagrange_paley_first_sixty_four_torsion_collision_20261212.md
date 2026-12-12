# The first Paley quartet collision at rational 64-torsion is at q=12097

The [first 16- and 32-torsion collision calculations](https://github.com/eliottcassidy2000/math/commit/c195651ded6c730a952e51714218261c679628ec) continue one step. **The smallest prime-power field is F₁₂₀₉₇.** Two K₄ branch quartets there have the same trace −190 and full rational 32-torsion, but differ at 64:

| Branch quartet | Legendre parameter | Pole | Curve points | Rational 2-primary group |
|---|---:|---:|---:|---|
| {0,1,6050,11613} | 28 | 3 | 12,288 | C₃₂ × C₁₂₈ |
| {0,1,2,128} | 191 | 2 | 12,288 | C₆₄ × C₆₄ |

The curves therefore have identical full Frobenius polynomials (and hence all extension traces), but their 64-torsion groups have orders 2048 and 4096. Both have full E[32], of order 1024. The statement concerns the type of the whole preceding torsion layer, without requiring additional marked identifications at deeper levels.

## Minimality among odd prime powers

Write the rational 2-primary group as C_(2^a)×C_(2^b), a≤b. If the group at level 32 is not full, it already determines a, and the point count determines b. If level 32 is full and level 64 is not, a=5, so again two curves with the same count cannot differ unless the other is full at level 64. Thus a collision requires full E[64] on one side. Its order is divisible by 4096, and the Weil pairing forces q≡1 mod 64.

At q≤12097, the Hasse upper bound is below 16,384, so only point counts 4096, 8192, and 12,288 need consideration. For 4096 the candidate field orders at one modulo 64 are

    3969=3^4·7², 4033=37·109, 4097=17·241,
    4161=3·19·73, 4225=5²·13².

For 8192 they are

    8065=5·1613, 8129=11·739, 8193=3·2731,
    8257=23·359, 8321=53·157.

None is a prime power. For 12,288 the Hasse lower endpoint rounds up to 12,068; the first number at one modulo 64 is 12,097, which is prime. This rules out every smaller field, whether or not its quartets induce K₄.

## Literal verification

For the two Legendre models all three differences among 0,1,λ are squares. The listed poles have a square difference to each root, so the fractional map g(x)=1/(x−h) produces clique quartets with square twists. Scaling by the inverse of g(0), also a square, gives the displayed labels. The replay independently verifies the clique and counts points on the resulting monic quartic. Literal doubling of every affine point of each Legendre model gives the successive rational kernel sizes and therefore the two invariant factor types.

The search needed 60 candidate Legendre parameters passing the first square test; four had the target trace before both torsion types were found. Trial division in the same script certifies the only prime-power candidate at or below the witness field.

```js
function scan(p,N,k){
 const m=x=>(x%p+p)%p, R=new Int32Array(p).fill(-1),I=new Int32Array(p);
 I[1]=1;for(let x=2;x<p;x++)I[x]=m(-Math.floor(p/x)*I[p%x]);
 for(let x=0;x<p;x++)R[x*x%p]=x;
 const sign=x=>x===0?0:R[x]<0?-1:1;
 const A=Int8Array.from(R,(_,x)=>sign(m(x*(x-1))));
 const D=Int8Array.from(R,(_,x)=>sign(x));
 function torsion(l){
  let V=[],H=[],B=m(-1-l);
  for(let x=0;x<p;x++){const y=R[m(x*(x-1)*(x-l))];if(y===0)V.push([x,0]);if(y>0)V.push([x,y],[x,m(-y)]);}
  if(V.length+1!==N)throw Error(['trace mismatch',p,l,V.length]);
  for(let j=1;j<=k+4;j++){
   V=V.map(v=>{if(!v||!v[1])return null;const [x,y]=v,t=m((3*x*x+2*B*x+l)*I[m(2*y)]),X=m(t*t-B-2*x);return [X,m(t*(x-X)-y)];});
   H.push(1+V.filter(v=>!v).length);
  }
  return H;
 }
 let visited=0,traces=0;const found=new Map();
 for(let l=2;l<p;l++){
  if(R[l]<0||R[l-1]<0)continue;
  visited++;
  let S=0,t=p-l;
  for(let x=0;x<p;x++){S+=A[x]*D[t];if(++t===p)t=0;}
  if(p+1+S!==N)continue;
  traces++;
  const H=torsion(l);
  if(H[k-2]!==2**(2*(k-1)))continue;
  const rel=H[k-1];if(found.has(rel))continue;
  let h=0;for(let x=2;x<p;x++)if(x!==l&&[0,1,l].every(a=>R[m(a-x)]>=0)){h=x;break;}
  if(!h)continue;
  const u=[0,1,l].map(a=>I[m(a-h)]),i=I[u[0]];
  const Q=[0,...u.map(v=>m(v*i))].sort((a,b)=>a-b);
  if(Q.some((a,j)=>Q.slice(j+1).some(b=>R[b-a]<0)))throw Error('not clique');
  let count=p+2;
  for(let x=0;x<p;x++)count+=Q.reduce((z,r)=>z*sign(m(x-r)),1);
  if(count!==N)throw Error('bad quartic');
  found.set(rel,{Q,l,h,H});
  if(found.size===2)break;
 }
 return {p,N,k,visited,traces,found:[...found.values()]};
}
const factor=n=>{
 let a=[];for(let p=2;p<=n;p++)while(n%p===0){a.push(p);n/=p;}return a;
};
const eligible=[];
for(let q=65;q<=12097;q+=64)for(const N of [4096,8192,12288]){
 if((N-q-1)**2>4*q)continue;
 const f=factor(q);if(f.every(p=>p===f[0]))eligible.push([q,N,f]);
}
if(JSON.stringify(eligible)!==JSON.stringify([[12097,12288,[12097]]]))throw Error('minimality');
const R=scan(12097,12288,6);
if(R.found.map(x=>x.H[5]).join()!=='2048,4096')throw Error('witness');
console.log({eligible,...R});
```
