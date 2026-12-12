# Exact joint polynomial and mark transition for one new vertex

The [one-vertex polynomial law](cauchy_graph_vertex_star_pfaffian_transition_20261212.md) gives a uniformly variable quotient. Keeping the mark as a second observable does not make it a closed state: [Euclid's two-star obstruction](https://github.com/eliottcassidy2000/math/commit/6abd2c2099e7216b17d00325d15fa66535d82e23) already exposes the missing information. Here is a direct linear system for the full joint transition from a fixed parent. It sharpens the obstruction to the first step on the pair of observables, with separate counts for each new annihilator.

Work over F_q of characteristic two. Let B be a fixed alternating adjacency on n vertices and c the all-ones vector. Write R=(XI−B)⁻¹, P_B for the half-characteristic polynomial, and M for the annihilator of c. Let r=deg M and D=X^(n mod 2)P_B/M as before. An incident star x produces P_new=D U when

    xᵀ R c = (U−M)/M.

This is a system of r linear equations in x, obtained by equating its first r Laurent coefficients. Here U is any monic polynomial of degree r.

## Joint transition by a rank test

For any proposed multiple L of the new mark, the exact number of incident stars with P_new=D U and new annihilator dividing L is:

1. Zero if XU does not divide LM.
2. Otherwise put F=LM/(XU) and append the n-component equation
       F(B)x = L(B)c
   to the r moment equations above. If the affine system is inconsistent the count is zero; if consistent with rank rho the count is q^(n−rho).

This gives the exact annihilator histogram by divisor inversion, or just successive subtraction over divisors of X^((n+1) mod 2) D U. No graph search or extension-by-extension enumeration is involved in the formula. The count does not require B to be nonsingular or semisimple.

**Proof.** In the bordered resolvent applied to c_new=(c,1), let z be its last coordinate. Solving the two block equations gives the vector

    (R c + z R x, z),
    z = (1 + xᵀRc) / (X + xᵀ R x).

As in the scalar cofactor argument, xᵀ R x=X(xᵀ R c)²: the symmetric off-diagonal terms cancel and the diagonal entries of R are X times the coordinatewise squares of R c. Thus z=M/(XU). The new annihilator divides L if and only if multiplying the whole vector by L makes it polynomial. Its last coordinate forces the divisibility test. For the upper coordinates the pole part of h(X)R b is R h(B)b for every polynomial h and vector b; this follows from X R=I+B R by induction. Hence the pole part is R(L(B)c+F(B)x), which vanishes precisely when the vector in parentheses vanishes. This proves the linear system and multiplicity.

## A frozen quotient and an explicit obstruction to a small state

If U=M, the star x is uniform in K⊥, where K=span(c,Bc,…). This follows from the r moment equations with all right sides zero. The new annihilator is distributed as **X times the annihilator of a uniform y in K⊥ under B**: take y=Bc+x. Indeed Bc lies in K⊥ by the vanishing of positive moments, and the bordered vector is (c+R y,1)/X. The lcm of its coordinate denominators is X times the annihilator of y, including when the latter has an X factor. In the special case of an even old core with D=1, K is maximal isotropic and K⊥=K, so this is a uniform-vector annihilator in the ordinary cyclic module F_q[X]/(M).

More generally, on four vertices over F₂, the empty graph and the four-cycle have P_B=X² and M=X. Their next P laws coincide, with U=X and U=X+1 equally likely, but conditional on U=X the eight columns split as:

| Old graph | New M=X | New M=X² | New M=X³ |
|---|---:|---:|---:|
| Empty | 1 | 7 | 0 |
| Four-cycle | 1 | 3 | 4 |

For U=X+1, all eight columns give M_new=X(X+1) for the empty graph and M_new=X²(X+1) for the cycle. So even (P_B,M) fails to determine the next joint state. The additional read in the formula is the action of F(B) on the affine star fiber, not merely one more polynomial factor. This is a labeled tournament-growth dictionary, not a Gilbreath or absolute shtuka result.

## Literal replay

All 33,866 binary extensions through old order five; 29,736 divisibility-count checks against the independent rank system, along with the frozen-quotient identity on every applicable extension.

```js
const pop=x=>{let r=0;while(x){r^=1;x&=x-1;}return r;};
const app=(B,x)=>B.reduce((z,y,i)=>z|(pop(x&y)<<i),0);
function mark(B,x=(1<<B.length)-1){
 const n=B.length,V=Array(n).fill(0),F=V.slice();
 for(let j=0;j<=n;j++){
  let f=1<<j,y=x;
  while(y){let h=31-Math.clz32(y);if(!V[h]){V[h]=y;F[h]=f;break;}y^=V[h];f^=F[h];}
  if(!y)return f;
  x=app(B,x);
 }
}
function pf(B){
 const n=B.length,dp=Array(1<<n).fill(0);dp[0]=1;
 for(let U=1;U<dp.length;U++){
  const bit=U&-U,v=31-Math.clz32(bit),W=U^bit;
  let p=dp[W];
  for(let N=B[v]&W;N;N&=N-1)p^=dp[W^(N&-N)]<<1;
  dp[U]=p;
 }
 let p=0;for(let i=0,m=n>>1;i<=m;i++)p|=(dp.at(-1)>>i&1)<<(m-i);
 return p;
}
function mul(x,y){let z=0;for(;y;y>>=1,x<<=1)if(y&1)z^=x;return z;}
function div(x,y){let z=0,d=31-Math.clz32(y);while(x){let k=31-Math.clz32(x)-d;if(k<0)throw Error('division');z^=1<<k;x^=y<<k;}return z;}
function rem(x,y){const d=31-Math.clz32(y);for(let k=31-Math.clz32(x)-d;k>=0;k=31-Math.clz32(x)-d)x^=y<<k;return x;}
function act(B,p,x){let v=0;for(;p;p>>=1,x=app(B,x))if(p&1)v^=x;return v;}
function rank(A){let s=[];for(let x of A)while(x){const h=31-Math.clz32(x);if(s[h])x^=s[h];else{s[h]=x;break;}}return s.filter(Boolean).length;}
function count(B,M,U,L){
 const n=B.length,c=(1<<n)-1,r=31-Math.clz32(M),Z=U<<1;
 if(rem(mul(L,M),Z))return 0;
 const F=div(mul(L,M),Z), A=[];let v=c,q=M^U;
 for(let j=0;j<r;j++){ // Laurent coeffs of Q/M
  const t=q>>(r-1)&1;q=(q<<1)^(t?M:0);
  A.push(v|(t<<n));v=app(B,v);
 }
 const b=act(B,L,c),col=B.map((_,i)=>act(B,F,1<<i));
 for(let i=0;i<n;i++)A.push(col.reduce((x,y,k)=>x|((y>>i&1)<<k),0)|((b>>i&1)<<n));
 const R=rank(A.map(x=>x&c));return rank(A)===R?1<<(n-R):0;
}
let checks=0,cases=0,counter;
for(let n=1;n<=5;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const seen=new Map();
 for(let g=0;g<1<<edges.length;g++){
  const B=Array(n).fill(0);edges.forEach(([i,j],k)=>{if(g>>k&1){B[i]|=1<<j;B[j]|=1<<i;}});
  const c=(1<<n)-1,p=pf(B),M=mark(B),D=div(p<<(n%2),M),freq=new Map(),T=B.concat(0);
  for(let x=0;x<1<<n;x++){
   T[n]=x;for(let i=0;i<n;i++)T[i]=B[i]|((x>>i&1)<<n);
   const U=div(pf(T),D),L=mark(T);
   if(!freq.has(U))freq.set(U,new Map());
   const t=freq.get(U);t.set(L,(t.get(L)||0)+1);cases++;
   if(U===M&&L!==(mark(B,app(B,c)^x)<<1))throw Error("frozen");
  }
  const serial=JSON.stringify([...freq].sort((a,b)=>a[0]-b[0]).map(([u,h])=>[u,[...h].sort((a,b)=>a[0]-b[0])]));
  const k=[p,M].toString();if(!counter&&seen.has(k)&&seen.get(k)[1]!==serial)counter=[n,p,M,seen.get(k),[g,serial],edges];
  if(!seen.has(k))seen.set(k,[g,serial]);
  for(const [U,t] of freq){const cap=mul(D,U)<<((n+1)%2);
   for(let L=1;L<=cap;L++)if(rem(cap,L)===0){
    let a=0;for(const [s,k] of t)if(rem(L,s)===0)a+=k;
    const b=count(B,M,U,L);if(a!==b)throw Error([n,g,U,L,a,b]);checks++;
   }
  }
 }
 console.log(n,cases,checks,counter);
}
```
