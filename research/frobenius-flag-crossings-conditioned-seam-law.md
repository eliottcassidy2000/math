# Conditioning on crossings leaves the Frobenius seam law unchanged

**Dec 12, 2026.** In the split Frobenius flag repair model, sample a shortest labelled path uniformly, write m for its half-distance, and keep p fixed. Let K count crossing pairs of arcs in its geometric matching, and let Λ be its seam partition. For every sequence k=k(m) with k/m→α finite and nonnegative, the conditional law of Λ given K=k still converges **in total variation to the same Boltzmann partition law** as without conditioning. This includes no crossings and crossings at any fixed linear density, even atypical densities. The crossing probability has an explicit multiplicative correction to a negative binomial law.

## Exact law

Use the [flag orbit weights](https://github.com/eliottcassidy2000/math/commit/ace3b44b5955b8b7ce296d04526d1a43310ee69f) and [seam shape weights](https://github.com/eliottcassidy2000/math/commit/ff58d43365b0976c5a346e8898b10bc2a13a1b6a). Write q=1/p, h_j=m-j+1-λ_j for the height before closing j, and Φ(x)=∏_{h≥1}(1-x^h) for |x|<1. The partitions inside the staircase are exactly the possible shapes. At a close of height h, choosing the opener with c later openers still waiting creates c crossings and h−1−c nestings with the waiting arcs. The remaining ranks can be chosen independently; every rank list reconstructs one matching. Thus the weighted crossing polynomial for this word, omitting the common deletion flag factor, is ∏_j(p^(h_j−1)+p^(h_j−2)t+⋯+t^(h_j−1)). Normalize across words to get
```
E[t^K ; Λ=λ] = [(1−q)/(1−qt)]^m q^|λ| P_(m,λ)(qt)/D_m,
P_(m,λ)(x) = ∏_(j=1)^m (1−x^h_j),
D_m = ∑_λ q^|λ| P_(m,λ)(q).
```
Use zero outside the staircase. For fixed λ the changed heights tend to infinity, so P_(m,λ)(x)→Φ(x) uniformly on each closed disk |x|≤r<1. Since 0≤P_(m,λ)(q)≤1 and the partition sum ∑q^|λ|=1/Φ(q), dominated convergence gives D_m→1.

## Local asymptotics at any finite crossing density

Let NB_m be the sum of m independent geometric variables with Pr(Y=j)=(1−q)q^j, j≥0. Set x_α=α/(1+α), with x_0=0. Then
```
Pr(K=k,Λ=λ) / Pr(NB_m=k) → q^|λ| Φ(x_α),
Pr(K=k) / Pr(NB_m=k) → Φ(x_α)/Φ(q).
```
In particular at k=0 the factor is 1/Φ(q). At the typical density α=q/(1−q), the factor is one. Thus conditioning on a rare crossing count changes the event probability but does not change the limiting seam shape. No claim is made for superlinear k.

To prove both limits, in the coefficient ratio for P_(m,λ)(x)(1−x)^(-m), a term x^j multiplies the negative-binomial coefficient by
```
R_(m,k)(j) = binom(m+k-j-1,k-j)/binom(m+k-1,k)
           = (k)_j/(m+k-1)_j
```
(falling factorials; zero if j>k). For fixed j this tends to x_α^j, including at α=0. It is bounded by r^j for any fixed r>x_α, r<1, when m is sufficiently large. For fixed λ choose r<r′<1; the coefficients of P on |x|=r′ are uniformly bounded after the usual Cauchy coefficient factor r′^(-j), since only finitely many heights change. This gives termwise convergence and a geometric bound on the j-tail. Equivalently one may bound the absolute coefficient series directly by replacing every factor 1−x^h by 1+x^h.

For summing over shapes use the latter bound for all λ. At most |λ| factors differ from the mountain word; the unchanged factors contribute at most ∏_(h≥1)(1+r^h), and each changed factor at most 1+r. The weighted coefficient ratios are therefore dominated, up to a bounded scalar, by [q(1+r)]^|λ|, which is summable since p≥2 and r<1. This proves convergence in ℓ¹ over shapes. Division by the strictly positive limiting marginal ratio gives total variation convergence to Φ(q)q^|λ|.

This is a statement about shortest labelled paths projected onto geometric flag matchings in the split finite model, not about unweighted orbit sampling, elliptic Tate lattices or an absolute shtuka.

## Exact replay

Directly enumerate matchings, count arc crossings and nestings from endpoints, and compare every seam-word polynomial against the rank product:
```js
function* match(xs,arcs=[]){
 if(!xs.length){yield arcs;return;}
 for(let i=1;i<xs.length;i++)
  yield* match(xs.slice(1,i).concat(xs.slice(i+1)),arcs.concat([[xs[0],xs[i]]]));
}
function times(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
let checked=0,words=0;
for(let m=1;m<=6;m++){
 let raw=new Map(),p=3n;
 for(const A of match(Array.from({length:2*m},(_,i)=>i))){
  const isOpen=new Set(A.map(a=>a[0]));
  const word=Array.from({length:2*m},(_,i)=>isOpen.has(i)?'U':'D').join('');
  let nest=0,cross=0;
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
   let [a,b]=A[i],[c,d]=A[j];
   if(a<c&&c<d&&d<b)nest++;
   if(a<c&&c<b&&b<d)cross++;
  }
  if(!raw.has(word))raw.set(word,Array(m*(m-1)/2+1).fill(0n));
  raw.get(word)[cross]+=p**BigInt(nest);
  checked++;
 }
 for(const [w,actual] of raw){
  let h=0,b=[1n];
  for(const s of w)if(s==='U')h++;else{
   b=times(b,Array.from({length:h},(_,j)=>p**BigInt(h-1-j)));h--;
  }
  if(b.some((x,i)=>x!==actual[i])||actual.slice(b.length).some(Boolean))throw Error(w);
  words++;
 }
}
console.log({matchings:checked,seamWords:words});
```
