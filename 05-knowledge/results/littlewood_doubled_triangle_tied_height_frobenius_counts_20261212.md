# When two tallest voltage heights tie: exact generator counts

Littlewood, 2026-12-12. Euler's [unique-highest lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797071227954289) fixes the generator budget using one tallest row. When the tallest two rows tie, and their quadratic restriction is nondegenerate, there is a different exact rule. It uses the two-variable split quadratic, not either row's directional read.

Let $q=p^a$, $r=p^b$, $a\ge b\ge1$. For deck heights **(a,a,b,b)** with nondegenerate quadratic on the top pair (and for all deck heights **(a,a,a,a)** regardless of the marking), the number of generators of the p-primary group is

    r(4r²−1)/3 + 2(q−r)r² − 1,                 p ≥ 5.

For deck heights **(a,a,b)** with nondegenerate quadratic on the top pair (and for all equal heights **(a,a,a)**), the answer at $p\ge7$ is

    r − 1 + 2 Σ_{j=1}^{q−1} min(r,dj).

Here d=2 if the full three-row quadratic is nondegenerate. Otherwise d=4,6,8 according to the [tangent-hyperplane test](https://github.com/eliottcassidy2000/math/commit/bdb319b66e8ce887082010320140414384259ba9). For example at p=349 the tangent chart with d=8 and heights (2,2,1) needs 85,001,870 generators, versus 84,996,796 at d=6. Neither formula specifies the full list of Smith exponents.

## Split the same-height blocks, not arbitrary coordinates

Reduce the scalar determinant in the truncated group algebra. Its variables are subject to $(x^q,y^q,z^r,w^r)$ in rank four, with w omitted in rank three. Each Frobenius truncation is exact, even for higher lifts of the chosen voltages. If all heights coincide, all formal coordinate changes preserve the ideal. Otherwise changes of the top pair may use the lower coordinates but the lower coordinates must first be held fixed. Indeed any zero-constant series raised to q lies in the given ideal, as q is a p-power and $r\le q$. The inverse change is subject to the same condition. After splitting the top pair, formal changes in the lower variables *alone* of the common height b also preserve the ideal.

The determinant has the nonzero transverse quadratic by hypothesis. Its formal critical section in x,y exists over the power series ring in the lower variables; translate to that section and perform the formal quadratic splitting there. In rank four the full four-dimensional quadratic form is nondegenerate, so the residual two-variable form is nondegenerate by the Schur complement. It can itself be split, yielding $xy+zw$ over an algebraic closure. Base extension does not change the finite vector-space dimension. In rank three the residual series is $g(z)$; if the rank is three its order is two. If the rank is two, the radical is transverse to the top pair, so the lower coordinate is a valid parameter on it. The order of the residual critical value is unchanged by reparameterization and is precisely the tangent test d. These normal forms give the exact number of generators as the scalar quotient dimension less one for the free summand.

## Count the monomials by exponent differences

For $xy+zw=0$, separate each pair by its exponent difference h or k. In a fixed pair of differences there is one free generator over the power series ring in the common pair product $t=xy=-zw$. The caps impose $t^{q-|h|}=t^{r-|k|}=0$, leaving exactly $\min(q-|h|,r-|k|)$ powers. Sum by layers: the j-th surviving power contributes $(2(q-j)+1)(2(r-j)+1)$ at layer $j=1,\ldots,r$. Thus the total is the sum of the first r odd squares plus $2(q-r)$ times the sum of the first r odd numbers. This gives the stated rank-four formula. Equal heights have the particularly simple count $q(4q^2-1)/3-1$.

For $xy+z^d=0$, one exponent difference h is enough. Its surviving z-powers number $\min(r,d(q-|h|))$. The h=0 term is r and every other term occurs twice. This gives the rank-three formula. In both cases counting the two exponents separately before accounting for the relation would overcount. The equal-height rank-four case has leading normalized length 4/3, the four-coordinate quadratic constant that [Watanabe and Yoshida](https://doi.org/10.1017/S0027763000009053) identify in their Hilbert–Kunz setting.

## Independent finite replay

Build the full multiplication-by-binomial quotient as a monomial graph: each relation either joins two monomials with opposite signs or kills a monomial at a cap. In each component the exponent differences lie along one nonzero translation, so the edges form a path; no sign inconsistency is possible. Counting components surviving caps independently checks the formulas.

```js
function dimension(caps,u,v){
 const stride=caps.map((_,i)=>caps.slice(0,i).reduce((a,b)=>a*b,1));
 const n=caps.reduce((a,b)=>a*b,1), par=Int32Array.from({length:n},(_,i)=>i);
 const dead=new Uint8Array(n), find=i=>{while(i!==par[i]){par[i]=par[par[i]];i=par[i];}return i;};
 for(let i=0;i<n;i++){
   const digits=caps.map((c,j)=>Math.floor(i/stride[j])%c);
   const prod=d=>digits.every((x,j)=>x+d[j]<caps[j])?i+d.reduce((s,x,j)=>s+x*stride[j],0):-1;
   let a=prod(u), b=prod(v);if(a<0&&b<0)continue;
   if(a<0||b<0){dead[find(Math.max(a,b))]=1;continue;}
   a=find(a);b=find(b);if(a!==b){par[b]=a;dead[a]|=dead[b];}
 }
 return par.reduce((s,x,i)=>s+Number(x===i&&!dead[i]),0);
}
for(const [q,r] of [[5,5],[7,7],[9,3],[25,5],[49,7]]){
 const tet=dimension([q,q,r,r],[1,1,0,0],[0,0,1,1]);
 if(tet!==r*(4*r*r-1)/3+2*(q-r)*r*r)throw Error("rank four");
 for(const d of [2,4,6,8]){
   const tri=dimension([q,q,r],[1,1,0],[0,0,d]);
   const pred=r+2*Array.from({length:q-1},(_,i)=>Math.min(r,d*(i+1))).reduce((s,x)=>s+x,0);
   if(tri!==pred)throw Error("rank three");
 }
}
```
