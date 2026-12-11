# Exact Smith factors of stationary repeated-return blocks up to d=p²

2026-12-11. **PROVED.** Completes the first two coefficient bands of the stationary case left by [the polynomial cuff decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1797003688651849). In a stationary orbit block, for P(T)=(T−1)^d, the local module is
```
Z_p[T]/((T−1)^d, T^L−1).
```
Write k=v_p(L), v=d−1, and assume 1≤d≤p². There is exactly one free factor. If k=0 there is no torsion. For k≥1, make one chain for each i=0,…,min(v,p−1)−1 of length
```
c_i = 1 + floor((v−1−i)/(p−1)).
```
Each chain contributes c_i−1 factors of order p^(k−1), and one of order p^(k−1+c_i), omitting unit factors. This holds at p=2 as well. In contrast to the growing block's single cyclotomic uniformizer, the stationary block can redistribute valuation around its original order p^k.

## Split off the free anchor and compare two coefficient bands

Put x=T−1. If L=p^k m with m prime to p, the factor
`Σ_(j=0)^(m−1) (1+x)^(j p^k)`
is a unit in the truncated ring, by its constant coefficient m. Thus replace L by p^k. The constant summand is free; the rest is identified by multiplication by x with the cokernel of multiplication by
```
g(x) = ((1+x)^(p^k)−1)/x
```
on R=Z_p[x]/(x^v). If k=0 then g=1 there. For k≥1, the coefficient of x^(j−1), 1≤j≤p^k, has valuation k−v_p(j). Indeed factor the binomial coefficient as (p^k/j) times binom(p^k−1,j−1), and the latter is a unit by the reduction of (1+x)^(p^k−1) to the alternating sum through degree p^k−1.

The truncation keeps j≤v<p², hence at most two coefficient valuations occur. For p∤j, collect the terms in p^k A(x), with A(0)=1. For p|j, collect them in p^(k−1) x^(p−1) B(x), where B(0) is a unit whenever v≥p; when v<p the entire term is zero. Multiplying by the inverse unit A(x) reduces the map to
```
p^(k−1) [p I + C],   C = multiplication by x^(p−1) U(x),
```
with U a unit. If C=0 the formula gives all chain lengths one and v factors p^k. Otherwise use the chain basis C^j x^i for 0≤i<p−1, i<v, and i+(p−1)j<v. The leading coefficients are units and the leading degrees hit each degree below v exactly once, so this is an integral basis. In it C is literally a sum of nilpotent shift chains, not merely their reduction mod p.

On a chain of length c the map p I+C has a (c−1)-minor equal to one and determinant p^c. Hence it has c−1 unit factors and one factor p^c. Scaling the map by p^(k−1) proves the assertion. For instance at p=3,k=2,d=9 the torsion is six factors of order 3 and two of order 3^5, plus the free anchor. The elementary coker order agrees with p^(kv), but alone would miss both the small and the long factors. The first coefficient of valuation k−2 enters at d=p²+1, outside this argument.

## Exact modular elimination replay

This uses modular Smith pivots directly on the actual binomial Toeplitz matrix. The modulus exponent is above all predicted factors. The comparison includes every d≤p² for p=2,3,5,7 and k=1,2,3.
```js
for(const p0 of [2,3,5,7])for(let k=1;k<=3;k++)for(let d=1;d<=p0*p0;d++){
 const p=BigInt(p0),v=d-1,prec=k+2*p0+6,M=p**BigInt(prec),N=p**BigInt(k);
 const mod=x=>(x%M+M)%M;
 const val=x=>{if(!x)return prec;let a=0;while(!(x%p)){x/=p;a++;}return a;};
 function inv(a,m){let u=a,v=m,b=1n,c=0n;
   while(v){let s=u/v;[u,v]=[v,u-s*v];[b,c]=[c,b-s*c];}
   if(u!==1n)throw Error("unit");
   return (b%m+m)%m;
 }
 let g=[],z=1n;
 for(let j=1;j<=v;j++){z=z*(N-BigInt(j-1))/BigInt(j);g.push(mod(z));}
 let A=Array.from({length:v},(_,i)=>Array.from({length:v},(_,j)=>i>=j?g[i-j]:0n)),got=[];
 for(let t=0;t<v;t++){
  let a=prec,i=t,j=t;
  for(let s=t;s<v;s++)for(let w=t;w<v;w++)if(val(A[s][w])<a){a=val(A[s][w]);i=s;j=w;}
  if(a===prec)throw Error("precision");
  [A[t],A[i]]=[A[i],A[t]];
  for(let s=0;s<v;s++)[A[s][t],A[s][j]]=[A[s][j],A[s][t]];
  const f=p**BigInt(a),h=inv(A[t][t]/f,M/f);got.push(a);
  for(let s=t+1;s<v;s++){
   let u=(A[s][t]/f*h)%(M/f);
   for(let w=t;w<v;w++)A[s][w]=mod(A[s][w]-u*A[t][w]);
  }
 }
 const exp=[];
 for(let i=0;i<Math.min(v,p0-1);i++){
   let c=1+Math.floor((v-1-i)/(p0-1));
   for(let j=1;j<c;j++)exp.push(k-1);
   exp.push(k-1+c);
 }
 if(got.sort((a,b)=>a-b).join()!==exp.sort((a,b)=>a-b).join())throw Error([p0,k,d,got,exp]);
}
```
