# Paley even cuts: the hyperelliptic trace still reads a triangle bias

[Hadamard's cross-ratio/pole dictionary](https://github.com/eliottcassidy2000/math/commit/77f266ece10faad6c041e69a273540e522c83f96) extends to every even cut size m=2s≥4. More surprisingly, the mixed trace–triangle covariance alternates sign as m grows: positive at m=4, negative at m=6, positive at m=8, and so on whenever the relevant coefficient is nonzero.

Let q≡3 mod 4 be an odd prime power, q≥7, and take a uniform m-subset U of F_q, m<q. Write χ for the quadratic character, c(U) for the number of cyclic triangles in its Paley tournament, and

    T(U) = Σ_x Π_(u∈U) χ(x−u),    A(U)=−1−T(U).

Here A is the Frobenius trace of the monic squarefree even hyperelliptic model, with two rational points at infinity.

## Coordinates and moments

Normalize an ordered cut projectively to (∞,0,1,λ₁,…,λ_(m−3)). Put f(x)=x(x−1)Π_j(x−λ_j), of degree m−1, and a_f=−Σ_x χ(f(x)). The omitted point h (the inverse image of the original affine infinity) runs over the q−m+1 non-roots of f. The map x↦1/(x−h) sends the normalized ordered cut back to finite points. Multiplying the m differences gives f(x)/[f(h)(x−h)^m], because m−1 factors each contribute a minus sign and their h-dependent denominator is (−1)^(m−1)f(h). The last power is even, so the trace is χ(f(h))a_f. All maps with the same h differ by an affine map, which preserves or reverses every Paley arc together. Thus any induced statistic invariant under reversal, including cyclic-triangle counts, can be retained jointly with the trace. Each ordered normalized parameter-and-pole address contributes q(q−1)/m! to the unordered histogram.

Since Σ_h χ(f(h))=−a_f, even trace moments agree with the odd-degree family and odd trace moments are minus the next even moment of that family divided by q−m+1. No equidistribution across parameters or characteristics is assumed.

There are also exact trace moments without enumerating the parameter family. The first two raw moments of T are

    E T = q (−1)^s C((q−1)/2,s) / C(q,m)
    E T² = q−m + q(q−1)(−1)^s C((q−3)/2,s) / C(q,m).

At one evaluation x there are equally many positive and negative character values and one zero. The generating polynomial for sampling its distinct roots is (1−z²)^((q−1)/2). For different x,y the pair character has two zeros, sum −1, and generating polynomial (1−z)(1−z²)^((q−3)/2). The diagonal terms contribute q−m. This proves both formulas.

## What changes when a marked triple is cyclic

Fix a triple H within the cut and condition on including it. Put k=m−3, Q=(q−1)/2 and F=(1−z²)^(Q−3). For each x∉H let s₁,s₂,s₃ be its three character signs to H. The sum over the remaining k positions at this x is the coefficient of z^k in

    (s₁ s₂ s₃)(1−z²)^Q / Π_(i=1)^3(1+s_i z).

Since k is odd, this coefficient is unchanged by flipping all signs, and is symmetric. Hence it is α+β(s₁s₂+s₁s₃+s₂s₃). For signs (+++) the odd part of the generating function is −(3z+z³)F; for (++−) it is z(1−z²)F. Subtracting and solving gives

    α = −[z^(k−3)]F,     β = −[z^(k−1)]F.

For each pair of marks the sum of pair characters over x∉H is −1 minus the pair character evaluated at the third marked point. The three omitted evaluations add to −3 on a directed triangle (one in-arc and one out-arc at every vertex) and to +1 on a transitive triple. Therefore the sum of T over all cuts containing H is exactly (q−3)α if H is cyclic, and (q−3)α−4β otherwise.

Let ρ=(q+1)/(4(q−2)), the cyclic-triple density obtained by subtracting q times the number of ways to choose two out-neighbors of a vertex from the total number of triples. Drawing a marked triple in the uniform cut is equivalent to drawing the triple uniformly first and then completing it. Consequently

    Cov(c,A) = −4 C(m,3) ρ(1−ρ) β / C(q−3,m−3)
    β = (−1)^(s−1) C((q−7)/2,s−2).

Binomial coefficients outside their range are zero. The covariance therefore has sign (−1)^s when nonzero. The elliptic four-cut association is not universal: six-cut genus-two traces go in the opposite direction. This is a literal link between a tournament motif and a curve trace, rather than a field-independent reconstruction of the full cut.

## Replay

The code enumerates 707,705 even cuts at m=4,6,8 and verifies both raw moments and the mixed sums separately for cyclic and transitive marked triples.

```js
const choose=(n,k)=>{
 if(k<0||k>n)return 0;
 let a=1;for(let j=1;j<=k;j++)a=a*(n+1-j)/j;return Math.round(a);
};
function* subsets(n,k,j=0,pre=[]){
 if(!k){yield pre;return;}
 for(let a=j;a+k<=n;a++)yield* subsets(n,k-1,a+1,pre.concat(a));
}
let checks=0;
for(const q of [7,11,19,23]){
 const F=Array.from({length:q},(_,i)=>i),ch=Array(q).fill(-1);
 ch[0]=0;for(let a=1;a<q;a++)ch[a*a%q]=1;
 const X=F.map(x=>F.map(y=>ch[(x-y+q)%q]));
 const cycles=Array.from({length:q},()=>Array.from({length:q},()=>Array(q).fill(0)));
 let Ncy=0;
 for(const [i,j,k] of subsets(q,3)){
  const c=+(X[i][j]===X[j][k]&&X[j][k]===X[k][i]);
  cycles[i][j][k]=c;Ncy+=c;
 }
 for(const m of [4,6,8].filter(m=>m<q)){
  let t=0,u=0,ct=0,nt=0,count=0;
  for(const U of subsets(q,m)){
   let T=0,C=0;
   for(const row of X)T+=U.reduce((z,x)=>z*row[x],1);
   for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++)C+=cycles[U[i]][U[j]][U[k]];
   t+=T;u+=T*T;ct+=C*T;nt+=(choose(m,3)-C)*T;count++;
  }
  const s=m/2,v=(q-7)/2,W=choose(q-3,m-3),k=s-2;
  const A=k===0?0:(-1)**k*choose(v,k-1),B=(-1)**(k+1)*choose(v,k);
  if(count!==choose(q,m)||t!==q*(-1)**s*choose((q-1)/2,s)
     ||u!==(q-m)*count+q*(q-1)*(-1)**s*choose((q-3)/2,s)
     ||ct!==Ncy*(q-3)*A||nt!==(choose(q,3)-Ncy)*((q-3)*A-4*B))
    throw Error([q,m,t,u,ct,nt,A,B,W]);
  checks+=count;
 }
}
console.log({checks});
```
