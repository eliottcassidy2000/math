# All four-mark Pascal circuits that lift modulo four

Let \(Y=1+X\). Four distinct marks \(X^aY^b\) cancel modulo 4 with odd weights only in the following four translated configurations. The identities in the table are over the integers; consequently these are also exactly the supports of relations modulo \(2^e\) with odd weights for any \(e\ge2\).

| Normalized support \((a,b)\) | Integral identity |
|---|---|
| \((0,0),(0,1),(1,1),(2,0)\) | \(1-Y+XY-X^2=0\) |
| \((0,0),(0,2),(1,0),(1,1)\) | \(1-Y^2+X+XY=0\) |
| \((0,1),(0,2),(1,0),(2,0)\) | \(Y^2-Y-X-X^2=0\) |
| \((0,0),(0,3),(1,1),(3,0)\) | \(Y^3-1-3XY-X^3=0\) |

The fourth is the only case where literal weights in \(\{+1,-1\}\) stop working at mod 8. This completes the support classification beyond the [unsplit Smith calculation](./cauchy_gilbreath_unsplit_four_mark_integral_smith_20261212.md); see also [Nemenyi's even-mark correction budget](https://github.com/eliottcassidy2000/math/commit/7887d4fb2fa156a8621d370bcbb7789d4d0db43f). All of these concern the untruncated linear ledger.

## Proof

Factor out the minimum powers in each coordinate, and reduce modulo 2. Use the cases in [Nemenyi's binary classification](https://github.com/eliottcassidy2000/math/commit/e6dea8f8105620182e08ace3cd87a53ca95ccd0e). At either endpoint \(X=0\) or \(Y=0\), exactly two terms attain the minimum exponent and their leading values must cancel modulo 4.

**Disjoint minima, first case.** The binary proof yields \(Y^a,Y^{a+c},X^c,X^{c+a}\) with \(a,c\) dyadic. The \(Y\)-only terms must combine as a unit times \(Y^a(Y^c-1)\). If \(c\ge2\), the first surviving term modulo 4 in \(Y^c-1\) below degree \(c\) is at degree \(c/2\), of valuation one. Multiplication by \(Y^a\) preserves that first nonzero coefficient modulo 4 and the \(X\)-only terms cannot reach it. At the other endpoint the same argument with \(X=Y-1\) and the pair \(X^c(X^a-(-1)^a)\) forces \(a=1\). This is the third row of the table.

**Disjoint minima, second case.** The binary proof yields \(Y^a,Y^b,X^a,X^b\) with \(a<b\) dyadic. If \(a\ge2\), the coefficient at \(a/2\) of \(Y^a-Y^b\) has valuation one: the first binomial has valuation one and the second has at least two. The other terms cannot affect it. For \(a=1,b\ge4\) the coefficient at \(b/2\) obstructs likewise. The only remaining pair \(a=1,b=2\) has already been listed.

**Intersecting minima.** The support is \(1,X^a,Y^b,X^cY^d\) with all four exponents positive. If all exponents are even, taking the even coefficient section of the relation modulo 4 halves all exponents with the same weights: \((1+X)^{2m}=(1+X^2+2X)^m\), whose even coefficient part is \((1+X^2)^m\) modulo 4. Repeat until at least one exponent is odd. If both \(a,b\) were even at the primitive stage, differentiation of the binary relation would force both \(c,d\) even as well, impossible.

If \(a=1\), the binary relation gives \(d=1\) and \(c=b-1\) dyadic. The endpoint and leading coefficients force the normalized expression \(Y(Y^c-1-X^c)\). It vanishes modulo 4 only when \(c=1\), by its middle carry. The case \(b=1\) follows by swapping the two coordinate zeroes (use \(X\mapsto-1-X\), which preserves odd unit weights). These give the first two rows.

For \(a,b>1\) with exactly one odd, normalize to odd \(a\). The binary derivative case gives \(d=1\), and either \(c=a-1=b\) or \(c=a=b-1\), with \(b\) a power of 2. If \(b=2\), then \(c>1\) and the coefficient of \(X\) in the normalized expression is 2, an obstruction. If \(b\ge4\), the coefficient at \(b/2\) from \(Y^b\) gives valuation one, and the two terms involving positive powers of \(X\) start strictly later. If both \(a,b\) are odd and greater than one, the binary classification gives \(a=b=3,c=d=1\), the fourth row of the table.

No nontrivial dilation of those three intersecting supports can lift. It is enough to rule out doubling, by the even coefficient section. For the doubled first two supports, one of \(a,b\) equals 2 and \(c,d>1\); the corresponding first derivative at \(Y=0\) or \(X=0\) receives exactly a unit times 2, since the mixed term vanishes to order at least two. The doubled unsplit support fails by the [Smith calculation](./cauchy_gilbreath_unsplit_four_mark_integral_smith_20261212.md), or the linear coefficient \(b=6\) at \(X=0\).

A common monomial translation does not change whether cancellation occurs: monic polynomial multiplication by \(X^aY^b\) is injective over the coefficient ring.

## Independent finite replay

```js
const N=14,R=2*N+1,P=[[1]],M=[];
for(let i=1;i<=N;i++)
 P.push(Array.from({length:i+1},(_,k)=>((P[i-1][k]??0)+(P[i-1][k-1]??0))%4));
for(let a=0;a<=N;a++)for(let b=0;b<=N;b++){
 let bits=0n;for(let k=0;k<=b;k++)bits|=BigInt(P[b][k]%2)<<BigInt(a+k);
 M.push({a,b,bits,c:Array.from({length:R},(_,i)=>P[b][i-a]??0)});
}
const S=new Map(),rel=new Map();
for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++){
 const z=M[i].bits^M[j].bits,old=S.get(z)??[];
 for(const [u,v] of old){
  if(u===i||u===j||v===i||v===j)continue;
  const T=[i,j,u,v].map(k=>M[k]);
  const a=Math.min(...T.map(t=>t.a)),b=Math.min(...T.map(t=>t.b));
  const key=T.map(t=>[t.a-a,t.b-b].join(',')).sort().join(';');
  if(rel.has(key))continue;
  let lift=false;
  for(let m=0;m<8;m++){
   const s=[1,...Array.from({length:3},(_,i)=>m>>i&1?-1:1)];
   if(T[0].c.every((_,k)=>T.reduce((t,r,j)=>t+r.c[k]*s[j],0)%4===0))lift=true;
  }
  rel.set(key,lift);
 }
 old.push([i,j]);S.set(z,old);
}
const lift=[...rel].filter(([,v])=>v).map(([k])=>k).sort();
const want=['0,0;0,1;1,1;2,0','0,0;0,2;1,0;1,1','0,0;0,3;1,1;3,0','0,1;0,2;1,0;2,0'];
if(rel.size!==57||String(lift)!==String(want))throw Error('classification');
console.log({binarySupports:rel.size,lift});
```
