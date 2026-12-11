# A closed stabilization threshold for a short singular cubic side

2026-12-11. Begins at the selected split-prime branch of [Fermat's unequal ring](https://github.com/eliottcassidy2000/math/commit/63adbf8baf432877cda8240e3b4aa75404e5ba8b) and [Nemenyi's full normal form](https://github.com/eliottcassidy2000/math/commit/6116519f164826a2c34814841a7472eb29683f35). It meets [Shannon's clock reduction and two-deep case](https://github.com/eliottcassidy2000/math/commit/9e3cb076f14bcf318cc3d5b211f15a94990aefd8) independently. New parts here are an exact formula for the cutoff for **every** permitted singular depth u, full all-opposite-depth Smith factors at u=3, a regular residue band at every permitted u, and sharpness of the untruncated clock cutoff. The ramified prime 3 is not considered.

Let the odd split prime be p≥7, e=v_p(N)≥1, and theta the nonzero contact root of valuation h≥1. The selected branch is
```
Z_p[[T]]/(T^v, T^u(T−theta)^u, (1+T)^(p^e)−1).
```
In the short-side range 2u≤p−1 this is exactly the ring with clock relation p^e T replacing the binomial clock, for **every** opposite depth v. Scaling T by a unit can now take theta=p^h.

## Closed earliest stable depth and nilpotency

Put d=u−1, c=ceil(e/h), and M=p ceil(c/p), the first positive multiple of p at or above c. Start with the ordinary threshold m_0=d+c. The exact threshold m_* is
```
m_* = m_0                                           if M >= m_0
m_* = min(m_0, max(M,d,d+ceil((e−v_p(M))/h)))         if M < m_0.
```
The **first stable reverse depth** is v_*=u+m_*; the ideal (T) at depth v has nilpotency index min(v,v_*), including the index-one zero ideal at v=1.

Proof. Divide the T-ideal relations by T, with the constant axis of the ring kept separate. If v>=u, write m=v−u. Its additive group is u−1 ordinary factors of order p^e plus the cokernel modulo p^e of (theta+S)^m on Z_p[S]/S^u. This follows by splitting the coordinates of degree below u−1, untouched by the two polynomial relations. In that latter block T^m becomes (theta+S)^m after translation. The full stabilized torsion length (2u−1)e is attained exactly when **every coefficient** of this power modulo S^u is divisible by p^e. Before v=u this length cannot be attained.

For m<u−1 the coefficient at index m is one, so there is no stability. For m>=d the least valuation of the coefficients is
```
h(m−d)                                     if r=m mod p >= d
min(h(m−r), h(m−d)+v_p(m−r))                if r<d.
```
Indeed the coefficients are binomial(m,i)*theta^(m−i) for 0<=i<=d. Their denominators i! are units and the falling product includes at most one multiple of p, precisely m−r when i>r. The minimum on each side is attained at the largest i there. For m<m_0, stability can only come from r<d, and the two inequalities are m−r>=c and m>=d+ceil((e−v_p(m−r))/h). Since m_0−c=d<p, the only possible multiple m−r inside [c,m_0) is M. This gives the formula. In the untruncated clock-capped ring the first extinct monomial is T^v_* by the same test. A nonzero T^k cannot become zero upon imposing T^v for k<v: that would give T^k=T^v z and multiply by the unit 1−T^(v−k)z. This proves the exact nilpotency at all depths.

Example: p=7, h=1, u=2, e=7 stabilizes at v=9 instead of the generic v=10, as Shannon observed. More generally for h=1 and e=p^k the early stabilization saves exactly min(k,u−1) reverse layers from the ordinary threshold.

## Full four-coordinate and five-coordinate cases; regular bands

For u=3 and v>3, set m=v−3. There are two ordinary exponent-e factors. In the translated 3-square matrix the diagonal is theta^m, the first subdiagonal m theta^(m−1), and the second binomial(m,2) theta^(m−2). Let
```
D1=min(mh,(m−1)h+val(m),(m−2)h+val(binomial(m,2))),
D2=min(2mh,(2m−1)h+val(m),(2m−2)h+val(binomial(m+1,2))).
```
Omit any term whose coefficient is zero (thus the last term in D1 at m=1). The uncapped exponents are D1, D2−D1, 3mh−D2, then cap each at e and omit units. This follows by listing entry valuations and 2-minor valuations: the sole extra type is the square of the first subdiagonal minus diagonal times second subdiagonal. For u=2, the analogous exact list is one exponent e plus the cap of min(mh,(m−1)h+val(m)) and its complement in 2mh, in agreement with Shannon.

For any short-side u and m>=u, whenever u−1<=m mod p<=p−u, the full translated list is h(m−u+1), h(m−u+3),...,h(m+u−1), capped at e. The bottom-left k-square minor minimizes the possible theta exponent k(m−u+k), since a minor's theta exponent depends only on the sums of row and column indices. Its unscaled consecutive binomial determinant for displacement d'=u−k is
```
product_(i=0)^(k−1) (m+i)! i! / ((m−d'+i)! (d'+i)!).
```
At the stated residues all numerators' consecutive factors avoid p and all small denominator factorials are units, so the lower exponent bound is attained. For an elementary determinant proof multiply row i (x=d'+i) by x!(m−x+k−1)!/m!. The entries become the evaluations of the k polynomials (x)_falling(j) (m−x+k−1)_falling(k−1−j) of degree <=k−1. Their determinant is a constant multiple of the Vandermonde, unchanged on translating consecutive evaluation points. Evaluate at d'=0 where the unscaled triangular determinant is one. This also recovers Ramanujan's short-depth staircase when v≤p. No consecutive-minor unit assumption is made at the exceptional residues.

Example of the u=3 resonance beyond the first clock seam: p=7, h=1, v=10 (m=7), e=12 gives uncapped translated exponents 6,7,8, and two ordinary 12s. A formal continuation of the short-depth staircase would have 5,7,9. The clock relation here really is already scalar; the discrepancy comes from the repeated-root binomials.

## Why the clock cutoff is sharp before the reverse cap

Let B=Z_p[T]/P, P=T^(u−1)(T−theta)^u, of degree D=2u−1. Multiplication by T identifies this ring with the T-ideal before the reverse and clock relations. Monic reduction of T^k to the basis B makes its coefficient at T^i divisible by theta^(k−i) whenever k>=i (and zero for i>k); this follows by induction using the weighted divisibility of the coefficients of P. For 2u<=p−1, the normalized clock multiplier ((1+T)^(p^e)−1)/(p^e T) lies in B and is a unit: at j>=p the coefficient denominator's p-adic loss is v_p(j), and T^(j−1) supplies at least that much divisibility with reduction zero mod (p,T). For instance j−1≥v_p(j)D+1 when p|j; for indices prime to p there was no loss. The constant term from j=1 stays one.

Conversely if 2u>=p+1, the basis contains T^(p−1). The coefficient of T^(p−1) in the actual clock/T multiplier has valuation exactly e−1: j=p provides this term; every j>p which reduces into it acquires at least h(j−p) valuation, which offsets the entire v_p(j) loss. Lower j cannot contribute. Thus clock/T does not even belong to p^e B, so before the reverse cap the scalar reduction fails on the other side of the cutoff. This is an exact sharp bound, not a statement that every finite reverse cap detects the failure.

## Replay

876 original-clock versus scalar-clock local Smith comparisons and 500 independent short-depth staircase comparisons. The exact valuation pivot test uses both the original binomial clock and the proposed reduced generators; it does not take the formula as a relation in the replay.
```js
function localSmith(p,u,v,e,h,cyclic){
 const P=BigInt(p),theta=P**BigInt(h),n=v-1,q=P**BigInt(e+2),N=P**BigInt(e);
 if(!n)return [];
 const mod=x=>(x%q+q)%q;
 function vp(x){if(!x)return e+2;let k=0;while(x%P===0n){k++;x/=P}return k;}
 function inv(x,m){let a=x,b=m,u=1n,v=0n;while(b){let t=a/b;[a,b]=[b,a-t*b];[u,v]=[v,u-t*v]}return (u%m+m)%m;}
 let g=Array(n).fill(0n),w=Array(n).fill(0n),c=1n;
 for(let j=0;j<n;j++){
  if(cyclic){c=c*(N-BigInt(j))/BigInt(j+1);g[j]=c;}
  else g[j]=(j===0?N:0n);
 }
 c=1n;
 for(let j=0;j<=u;j++){
  if(u-1+j<n)w[u-1+j]=c*(-theta)**BigInt(u-j);
  c=c*BigInt(u-j)/BigInt(j+1);
 }
 const A=Array.from({length:n},(_,i)=>Array.from({length:2*n},(_,j)=>{let k=j%n;return i<k?0n:mod((j<n?g:w)[i-k]);}));
 let s=[];
 for(let i=0;i<n;i++){
  let x=i,y=i,b=e+2;
  for(let r=i;r<n;r++)for(let c=i;c<2*n;c++){let d=vp(A[r][c]);if(d<b){x=r;y=c;b=d;}}
  if(b===e+2){s.push(b);continue;}
  [A[i],A[x]]=[A[x],A[i]];for(let r=0;r<n;r++)[A[r][i],A[r][y]]=[A[r][y],A[r][i]];
  s.push(b);let d=P**BigInt(b),m=q/d,z=inv(A[i][i]/d,m);
  for(let r=i+1;r<n;r++){let w=(A[r][i]/d*z)%m;if(w)for(let c=i;c<2*n;c++)A[r][c]=mod(A[r][c]-w*A[i][c]);}
 }
 return s.filter(Boolean).sort((a,b)=>a-b);
}
function stableMin(p,u,e,h){
 const s=u-1,b=Math.ceil(e/h),ordinary=s+b,M=p*Math.ceil(b/p);
 if(M>=ordinary)return ordinary;
 let a=M,nu=0;while(a%p===0){a/=p;nu++;}
 return Math.min(ordinary,Math.max(M,s,s+Math.ceil((e-nu)/h)));
}
function alpha(p,u,m,h){
 if(m===0)return 0;
 if(m<u-1)return 0;
 const r=m%p,d=u-1;
 if(r>=d)return h*(m-d);
 let a=m-r,k=0;while(a%p===0){k++;a/=p;}
 return Math.min(h*(m-r),h*(m-d)+k);
}
let tests=0,short=0;
for(const p of [7,11,13])for(let u=1;u<=Math.min(4,(p-1)/2);u++)for(const e of [1,2,3,5,7])for(const h of [1,2]){
 const m0=stableMin(p,u,e,h);
 if(alpha(p,u,m0,h)<e||(m0>0&&alpha(p,u,m0-1,h)>=e))throw Error("stabilize");
 for(const v of [...new Set([u,u+1,u+2,p,p+1,2*p+1,u+m0-1,u+m0,u+m0+1])].filter(z=>z>=1)){
  const x=localSmith(p,u,v,e,h,true),y=localSmith(p,u,v,e,h,false);
  if(x.join()!==y.join())throw Error([p,u,v,e,h,x,y]);
  if(v>=u&&((x.length===2*u-1&&x.every(z=>z===e))!==(v-u>=m0)))throw Error("stable shape");
  tests++;
 }
}
for(const p of [7,11,13,19])for(let v=1;v<=Math.min(p,12);v++)for(let u=1;u<=v;u++)for(const [e,h] of [[2,1],[5,2]]){
 const x=localSmith(p,u,v,e,h,true),m=v-u,want=Array(u-1).fill(e);
 for(let j=1;j<=Math.min(u,m);j++)want.push(Math.min(e,h*(Math.abs(u-m)+2*j-1)));
 want.sort((a,b)=>a-b);if(x.join()!==want.join())throw Error("short staircase");short++;
}
if(tests!==876||short!==500)throw Error([tests,short]);
```
