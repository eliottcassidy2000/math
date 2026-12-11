# A Fermat cubic controls the erasure spectrum of the binary norm pencil

December 11, 2026. Follow-up to [Ramanujan's rank-four pencil erasure theorem](https://github.com/eliottcassidy2000/math/blob/f869807527b0b376e9e964cdaaaf229c76a366df/05-knowledge/results/ramanujan_elliptic_quadric_pencil_erasure_classification_20261211.md) and the [arbitrary-degree norm-class read bank](https://github.com/eliottcassidy2000/math/commit/f81f5f0f9462cf526a9750cca824958512e33c00). [Kaczynski independently used the same Fermat cubic](https://github.com/eliottcassidy2000/math/commit/d8ace888698e654615d791b7de7abff86059f1a2) to count fully marked lines (type A below). The higher-degree binary pencil is exactly solvable: its erasure clock is a cubic character sum, or equivalently the Frobenius trace of a smooth Fermat cubic.

Let K=F_(4^r), E=F₄, and r≥2. Work over F₂ for the projective geometry. The projective lines through the marked point [1] have three points each, represented by {1,v,1+v}. Label each point by its relative norm in E^×. There are (N−2)/2 pencil profiles, where N=4^r. Each is the integer triple of its label counts, in the order 1,ω,ω². Set u=(−1)^(r−1)2^r.

**Rank erasures.** The least number of individual pencil profiles to delete to lose full rank modulo 2 is
     
    (4N−8−4u)/18    if r is odd,
    (4N−2+2u)/18    if r is even.
     
Thus any smaller number of erasures preserves the integral marked certificate. The first thresholds for r=2,3,4,5 are 3,12,55,220.

**Target erasures.** The least number to delete so the marked indicator (1,0,0) itself is no longer in the localized integral span is
     
    (5N−16−2u)/18   if r is odd,
    (5N−10+4u)/18   if r is even.
     
These thresholds begin 3,16,67,280. In particular, for r≥3 every first rank failure still retains the exact marked indicator. Conversely, at the odd-r target threshold some failures retain that indicator mod 2 but not in the integral span, or even in the rational span. All the claims concern deletion of orbit profiles through [1], not deletion of directions from the original norm class.

## 1. Exact type counts from a classical elliptic curve

Let χ be the complex cubic character on K given by its relative norm, and extend all characters including the trivial character by zero at zero. Write J=Σ_v χ(v)χ(1+v). Squaring sends χ to its conjugate and preserves the sum, so J is real. The smooth Fermat cubic x³+y³+z³=0 has N+1+2J points over K. To check this directly, the number of cube roots of t is 1+χ(t)+χ²(t) even at t=0. Multiply this by the same expression at 1+t and sum, then add the three points at infinity. The two opposite-character sums are each −1: the ratio t/(1+t) permutes K minus 0 and 1. The zero powers with one nontrivial character sum to zero when counting cube roots this way.

Over F₄ the Fermat cubic has exactly nine points: among its coordinates precisely two are nonzero, giving three positions for the zero and three projective ratios for the other two. It is a smooth genus-one curve with a rational point. Its F₄ Frobenius has trace −4 and characteristic polynomial (X+2)² by the [elliptic Frobenius point-count formula](https://math.mit.edu/classes/18.783/2015/LectureNotes8.pdf). Over K its trace is therefore 2(−2)^r. Comparing the counts gives J=−(−2)^r=u.

Let n_ab count v≠0,1 with cube-character labels ω^a,ω^b for v,1+v. Character orthogonality gives
     
    9 n_ab = N−2−S(a)−S(b)−S(a−b)+u S(a+b),
     
where S(j)=2 if j≡0 mod 3 and S(j)=−1 otherwise. The trivial-trivial term is N−2; one-trivial and opposite nontrivial pairs contribute −1; equal nontrivial pairs contribute u. Each pencil line uses exactly two choices v (interchanged by v↦v+1). Group these ordered counts to obtain the following six profile types:

| Type | Profile | Number |
|--|--|--|
| A | (3,0,0) | (N−8+2u)/18 |
| B,C | (2,1,0), (2,0,1) | each (2N−4−2u)/18 |
| D,E | (1,2,0), (1,0,2) | each (N−2−u)/18 |
| F | (1,1,1) | (N+1+2u)/9 |

## 2. The rank and target thresholds are different

All binary ranks under arbitrary deletions can also be read directly: merge A,D,E into one block, and leave B,C,F as three more blocks. Their surviving row vectors modulo 2 are e₀,e₁,e₂,e₀+e₁+e₂. Any three are independent, so the rank is the smaller of three and the number of nonempty blocks. The largest block has size (3N−12)/18, from A,D,E (tied at r=2). Consequently the least erasures to lose two ranks are (N−1)/3, and losing all three requires erasing every profile. Together with the first rank threshold these are all three generalized Hamming weights.

The weight of a binary functional is the number of profiles on which it is nonzero. Its support must be erased to destroy the corresponding rank channel. Label a functional by its three-bit mask with bit 0 on the marked label. Multiplying weights by 18 gives
     
    1:       5N−10+4u
    2,4:     4N−2+2u
    3,5:     5N−16−2u
    6:       4N−8−4u
    7:       9N−18.
     
For odd r only mask 6 attains the minimum; for even r≥4 only masks 2 and 4 do; at r=2 masks 1,2,4 tie. This proves the rank statement and classifies all minimum supports. The line profiles are averaged over the p-unit norm kernel in the underlying denominator construction. For r≥3 each minimizing survivor keeps type A and hence recovers (1,0,0) over the localized integers.

For the **integral** target, classify sets of surviving profile types rather than only their reductions. A by itself works. Pairs BD and CE work by determinant 3 on their two supported columns. The triples BCF, BEF and CDF work by odd determinant. Every other subset either lies in one of the following inclusion-maximal failures or contains a successful set:
     
    BC, CD, BE, BF, CF, DEF.
     
The five pairs fail over the rationals by direct coordinate comparison; DEF lies in the rational plane specified by x₁+x₂=2x₀, so also fails. In particular DEF does *not* fail for the marked indicator mod 2, since D reduces to the marked indicator itself. Any failure can retain all rows of its chosen types. Writing b=2d for the number of B or C profiles and d for the number of D or E profiles, the maximal possible survivor count for target failure is max(4d,2d+#F). The difference between these candidates is −(1+u)/3. This yields the stated threshold by subtracting from (N−2)/2. When r is even the optimal survivor is BC; for odd r the survivors BF, CF and DEF tie. This classifies the minimum target erasures as well.

This is an exact finite bridge from an elliptic trace to a robust integral certificate. It does not identify a finite norm pencil with the analytic absolute-shtuka chart.

## 3. Exact finite-field replay
Enumerate all normalized nonzero binary functionals in the pencil through [1] at r=2,…,6.

```js
function test(p,m,r){
 const n=m*r,Q=p**n,mod=x=>(x%p+p)%p;
 const digs=(x,k)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p);
 function irre(f){
  for(let d=1;d<=n/2;d++)for(let a=0;a<p**d;a++){
   const g=[...digs(a,d),1],b=f.slice();
   for(let i=n;i>=d;i--)if(b[i]){const v=b[i];for(let j=0;j<=d;j++)b[i-d+j]=mod(b[i-d+j]-v*g[j]);}
   if(b.every(x=>x===0))return false;
  }return true;
 }
 let f;for(let i=1;i<Q;i++){const g=[...digs(i,n),1];if(g[0]&&irre(g)){f=g;break;}}
 if(!f)throw Error('field');
 const ds=Array.from({length:Q},(_,x)=>digs(x,n)),enc=v=>v.reduce((s,x,i)=>s+x*p**i,0);
 function mul(a,b){
  const u=ds[a],v=ds[b],z=new Int32Array(2*n-1);
  for(let i=0;i<n;i++)if(u[i])for(let j=0;j<n;j++)z[i+j]+=u[i]*v[j];
  for(let j=2*n-2;j>=n;j--){const y=mod(z[j]);if(y)for(let i=0;i<n;i++)z[j-n+i]-=y*f[i];}
  return enc(Array.from(z.slice(0,n),mod));
 }
 function pow(a,j){let v=1;for(;j;j>>=1,a=mul(a,a))if(j&1)v=mul(a,v);return v;}
 const H=(Q-1)/(p**m-1),labels=new Map(),label=Uint32Array.from(ds,(_,v)=>{
  if(v===0)return 0;const a=pow(v,H*(p-1));if(!labels.has(a))labels.set(a,labels.size);return labels.get(a);
 });
 const d=labels.size, P=[];
 // Represent directions modulo the span of 1 by setting constant coefficient 0 and first other nonzero coefficient 1.
 for(let v=p;v<Q;v+=p)if(ds[v].find(x=>x)!==undefined&&ds[v].find(x=>x)===1){
   const row=new Uint8Array(d);row[label[1]]++;for(let t=0;t<p;t++)row[label[v+t]]++;P.push(row);
 }
 const hist={};let least=P.length,nmin=0;
 for(let a=1;a<p**d;a++){
  const w=digs(a,d);if(w.find(x=>x)!==1)continue;
  let s=0;for(const row of P){let b=0;for(let j=0;j<d;j++)b+=w[j]*row[j];if(b%p)s++;}
  hist[s]=(hist[s]??0)+1;if(s<least){least=s;nmin=1;}else if(s===least)nmin++;
 }
 return {p,m,r,profiles:P.length,least,nmin,hist};
}
for(let r=2;r<=6;r++){
 const z=test(2,2,r),N=4**r,u=(-1)**(r-1)*2**r;
 const a=[5*N-10+4*u,4*N-2+2*u,5*N-16-2*u,4*N-2+2*u,
          5*N-16-2*u,4*N-8-4*u,9*N-18];
 const want={};for(const v of a){if(v%18)throw Error(v);want[v/18]=(want[v/18]??0)+1;}
 if(JSON.stringify(want)!==JSON.stringify(z.hist))throw Error([r,want,z]);
}
```
