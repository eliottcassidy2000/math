# A top-digit Witt blind spot for every finite precision

**PROVED, dimension three.** [Weil's two-digit example](https://github.com/eliottcassidy2000/math/blob/0e4fc340aeeb71a07a11eb96435c5d76c3f0271a/research/weil-witt-scalar-smith-blindness-and-divided-square.md) extends to each finite Witt length, provided the two closing arrows are placed at that length's top digit. This is not a compatible inverse-limit counterexample.

Let K be a perfect field, R=W_m(K) with m>=2, and tau=p^(m−1). For each nonzero w in K put
`
 A_w=E12+tau E23+tau[w] E31.
`
Then A_w³=0, the characteristic polynomial is X³, and f(A_w) has the same Smith type for every w≠0 and every f in R[X]. In contrast, reducing A_w gives N=E12, and dividing A_w² by tau gives the residue map C=E13+w E32. The common-frame invariant C²=wN separates w exactly. In particular a non-Frobenius-fixed w fails descent even after extending the residue field. No higher-length global gluing is asserted.

## Scalar Smith normal form

Since A³=0, the complete scalar bank is
`
 M = [[a,b,tau c],[0,a,tau b],[tau bw,tau cw,a]]
`
where w in a term multiplied by tau denotes any lift. If a is a unit the reduction is invertible. If a is not a unit and b is a unit, pivot on b. The remaining two-by-two block is exactly
`
 [[−a²/b,tau b],[tau bw,a]].
`
Here a*tau=0 and tau²=0. For r=v_p(a)<m−1 pivot on a; the Schur correction vanishes because the product divided by a has valuation at least 2(m−1)−r >=m. The resulting exponents (in sorted order) are 0,r,min(2r,m). For r>=m−1 the residual is tau times an invertible matrix over K, since the two off-diagonal entries divided by tau are units and the upper-left is zero. Its exponents are 0,m−1,m−1.

If both a and b are nonunits, the two terms tau b disappear. If c is a nonunit also, the w term vanishes, so there is nothing to show. Otherwise set v=min(v_p(a),v_p(b),m−1), divide by p^v, and work at length l=m−v. Multiply the resulting Smith diagonal back by p^v to recover the original valuations (zeros are saturated at m). If l=1 the divided matrix is a' I+b' N+c C over K; in the order e1,e3,e2 this is triangular, invertible for a'≠0, and has rank two otherwise since c and w are nonzero. If l>=2, at least one of a',b' is a unit. The a' unit case is invertible. In the remaining case pivot on b': the two-by-two residual is diagonal with entries −a'^2/b', a'. Both off-diagonal Schur terms are zero by a' p^(l−1)=0, and the other correction by p^(2l−2)=0. This finishes all cases.

## Scope and replay

At each length m the example is invisible to every scalar-polynomial Smith test, even with coefficients in the full ring, but reduces at length m−1 to E12, which has already lost w. It therefore cannot be assembled as these particular witnesses into one nontrivial compatible system. The ordinary next digit of a single fixed lift can reveal new information. The divided-square map is useful because it reads the *current* lost top digit before any length change. Compare the [marked triangle sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/0212c90cb4db34725cfddfcb8340a112264488bd/abstract-concepts/marked-distance-versus-full-distance-triangle-sidecar.md): vanishing individual coarse reports can retain a marked combination at finer precision.

The following replay checks all coefficient triples over W₂(F₄), W₃(F₄) and 5,000 fixed-seed triples at each of lengths four and five: 276,240 pairs. It computes Smith type by a minimum-valuation pivot, not by determinantal ideals truncated at the ambient length.

```js
let count=0;
for(let n=2;n<=5;n++){
 const Q=2**n,L=Q*Q,T=Q/2;
 const enc=(a,b)=>((a%Q+Q)%Q)+Q*((b%Q+Q)%Q);
 const add=(x,y)=>enc(x%Q+y%Q,Math.floor(x/Q)+Math.floor(y/Q));
 const mul=(x,y)=>{let a=x%Q,b=Math.floor(x/Q),c=y%Q,d=Math.floor(y/Q);return enc(a*c-b*d,a*d+b*c-b*d)};
 const neg=x=>enc(-(x%Q),-Math.floor(x/Q));
 const val=x=>{let a=x%Q,b=Math.floor(x/Q),j=0;while(j<n&&(a%2===0)&&(b%2===0)){j++;a/=2;b/=2}return j};
 const div=(x,j)=>enc((x%Q)/2**j,Math.floor(x/Q)/2**j);
 const I=new Map;function inv(x){if(!I.has(x)){for(let i=1;i<L;i++)if(mul(i,x)===1){I.set(x,i);break;}}return I.get(x)}
 function sm(M){let result=[];for(let k=0;k<3;k++){let i=k,j=k,d=n;for(let u=k;u<3;u++)for(let v=k;v<3;v++){let z=val(M[u][v]);if(z<d){d=z;i=u;j=v;}}result.push(d);if(d===n)continue;[M[i],M[k]]=[M[k],M[i]];for(let row of M)[row[j],row[k]]=[row[k],row[j]];
   let e=inv(div(M[k][k],d));for(let a=k+1;a<3;a++){let f=mul(div(M[a][k],d),e);for(let b=k;b<3;b++)M[a][b]=add(M[a][b],neg(mul(f,M[k][b])));}}return result.join();}
 function ev(a,b,c,w){const t=mul(T,b),z=mul(T,c);return sm([[a,b,z],[0,a,t],[mul(w,t),mul(w,z),a]])}
 let seed=17323;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>10)%L};
 for(let k=0;k<(n<=3?L**3:5000);k++){
 const [a,b,c]=n<=3?[k%L,Math.floor(k/L)%L,Math.floor(k/(L*L))]:[rng(),rng(),rng()];
 const w0=enc(0,1),w1=enc(-1,-1);
 if(ev(a,b,c,w0)!==ev(a,b,c,w1))throw Error([n,a,b,c]);
 count++;
 }
}
console.log(count);
```
