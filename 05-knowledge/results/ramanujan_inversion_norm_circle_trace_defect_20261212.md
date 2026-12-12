# The inversion graph and norm circle differ by one trace bit

The 32-point inversion graph is a complete Sidon seed in binary dimension ten, so it cannot simply be extended to a 33-point balanced cap. The [conic completeness result of Nagy, Theorem 2](https://doi.org/10.1016/j.jcta.2024.106001) treats the hyperbola with its nucleus and the norm ellipse as distinct constructions. Their single-insertion obstruction counts nevertheless share **the same elliptic curve**, with just one explicit bit of difference.

Let q=2^m with m odd, H={(v,1/v):v∈F_q^*}, and G=H∪{(0,0)}. For p=(a,b) outside G, let R_G(p) count triples of distinct points of G summing to p. Put w=ab. If w≠0, then w≠1, and the [norm-circle count](https://github.com/eliottcassidy2000/math/commit/f733d26c2e76e8640d16415e825a1222bda12483) for norm w satisfies

    R_G(p) = R_circle(w) − Tr_Fq/F2(1/w).

Here the trace on the right is read as the integer 0 or 1. When w=0, one instead has R_G(p)=(q−2)/6. For q=32 the resulting histogram for 3,4,5,6 triples is 155,155,217,465 respectively; the formula also covers every odd m. All forbidden triples for an outside point are disjoint, so the same numbers are its exact single-insertion deletion budgets.

## Proof

By the hyperbola symmetry (x,y)↦(s x,s^−1 y), normalize p=(1,w) when w≠0. For a nonzero u,v, two hyperbola points sum to (u,v) exactly when Tr(1/(uv))=0: their first coordinates are the roots of X²+uX+u/v. If either coordinate of the sum is zero, no distinct pair of hyperbola points gives that sum. Thus triples that include (0,0) contribute (1+χ(1/w))/2, where χ(t)=(-1)^Tr(t).

For triples wholly on H, mark a member (s,1/s). The product of the two coordinates of the remaining prescribed sum is 1+w+ws+1/s. Put d=1+w, t=ws+1/s and a₀=√w. The t-fiber has one element at zero and 1+χ(a₀/t) elements at t≠0. Omit t=d, for which one coordinate of the prescribed sum vanishes. For t≠0,d set z=t/d, A=a₀/d, B=1/d. The contribution to the marked count is half the sum of (1+χ(A/z))(1+χ(B/(z+1))) over z≠0,1, plus the t=0 contribution (1+χ(B))/2. As in the norm-circle calculation, the single sums are −2 and −1−χ(B), the mixed sum is χ(B)Kl(AB)−1, and χ(A)=1. The marked count is therefore (q−5+χ(B)Kl(AB))/2. Divide by three for the triples on H. It is exactly R_circle(w)−1. Adding the possible triple through the nucleus proves the trace defect.

For p on an axis, by symmetry take p=(1,0). The product for the remaining pair is (1+s)/s, and s/(s+1) runs through all of F_q except 0 and 1. Exactly q/2−1 of those values have trace zero when m is odd. Divide by three, with no contribution from the nucleus. The m-odd Sidon property can also be checked directly: H is Sidon by the quadratic equation above; a triple of H sums to zero only if x²+x+1 splits in F_q, which it does not when m is odd.

## Dictionary and audit

The [July whole-core crossing archive](https://github.com/eliottcassidy2000/math/commit/efc31ad5c3c890f8c2fa310ad37e0c2953459a1a) keeps the core together to preserve a cancellation lost by componentwise smoothing. Here the joint trace term must likewise stay intact: both conics have the same mixed term, but their two single terms and the nucleus differ. This is a literal map from the two conic insertion counts to one elliptic point count plus one bit. It does not identify the conics, recover joint triple incidences, or settle the 32-or-33 probe bracket.

The literal replay checks all 17,304 outside points over q=8,32,128. In particular the odd-degree small-field completeness and the dimension-ten histogram are checked without relying on cancellation at floating precision.

```js
function mod(a,b){while(a){const d=Math.clz32(b)-Math.clz32(a);if(d<0)break;a^=b<<d;}return a}
function compare(m){
 const q=1<<m,cut=q*q;
 let f;for(f=q+1;f<2*q;f+=2){let ok=true;for(let d=2;((31-Math.clz32(d))*2<=m);d++)if(!mod(f,d)){ok=false;break}if(ok)break}
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=f}return z}
 function pow(a,b){let z=1;while(b){if(b&1)z=mul(z,a);b>>=1;a=mul(a,a)}return z}
 function tr(a){let t=0;for(let j=0;j<m;j++){t^=a;a=mul(a,a)}if(t>1)throw Error("trace");return t}
 const U=Array.from({length:q},(_,i)=>i+q*pow(i,q-2)),T=new Uint16Array(cut),S=new Set(U), hist={};
 for(let i=0;i<q;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)T[U[i]^U[j]^U[k]]++;
 for(let z=0;z<cut;z++)if(!S.has(z)){
  const a=z&(q-1),b=z>>m,w=mul(a,b);
  let expected;
  if(!w)expected=(q-2)/6;
  else {
   const B=pow(1^pow(w,q/2),q-2),t=mul(pow(B,3),B^1);
   let kl=0;for(let x=1;x<q;x++)kl+=1-2*tr(x^mul(t,pow(x,q-2)));
   expected=(q+1+(1-2*tr(B))*kl)/6-tr(pow(w,q-2));
  }
  if(T[z]!==expected)throw Error(JSON.stringify({z,T:T[z],expected}));
  hist[expected]=(hist[expected]||0)+1;
 }
 return {q,f,checks:cut-q,hist};
}
console.log([3,5,7].map(compare));
```
