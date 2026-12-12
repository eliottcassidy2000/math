# Complete primary-mass dictionary for a uniform graph adjacency mod two

The [nilpotent shape law](https://github.com/eliottcassidy2000/math/commit/962164147a051ccfe1eb49205cde79b61d76bab8) has an exact extension to every rational canonical shape, including nonzero irreducible factors. The only coupling between different primary fields is **one global subtraction** for the forms having zero diagonal. This counts actual labeled graphs, not merely admissible Jordan shapes.

For each irreducible p let q_p=2^(deg p), let m_j(p) count elementary divisors p^j, put n_p=sum j m_j(p), H_p=sum_i (sum_(j>=i)m_j(p))^2, and o_p=sum_(j odd)m_j(p). Write P_q(k)=product_(i=1..k)(1-q^(-2i)). Use sign e_p=-1 at p=X and e_p=+1 otherwise. A shape is forbidden if m_j(p) is odd at an even j for p=X, or at an odd j for p!=X. Otherwise its exact probability is
```
P_2(floor((n-1)/2)) / product_(p,j) P_(q_p)(floor(m_j(p)/2))
  * [ product_p q_p^(-(H_p+e_p o_p)/2)
      - [all multiplicities even] product_p q_p^(-(H_p+n_p)/2) ].
```
Here n=sum_p (deg p)n_p. The second term can cancel the first entirely for an invertible semisimple shape; such a shape cannot occur for a nonempty simple adjacency. No other locally admissible shape is lost to this correction.

## Why the nonzero primary reverses the parity

Fix the operator A and count symmetric forms B for which A is self-adjoint and BA alternating. Distinct primaries are orthogonal: apply the polynomial primary projectors on either side of the pairing. On p-primary, the semisimple part of A is a power A^(2^K) for sufficiently large K divisible by deg p, so self-adjointness implies balance under scalars in F_(q_p). An F2-valued balanced form is the trace of a unique F_(q_p)-bilinear form, using the nondegenerate trace pairing. Alternation is preserved and reflected: scale a vector by all field scalars and use that squaring permutes the scalars.

At the zero primary, A itself is the nilpotent shift N, and B has free even self-moments B(x,N^j x), with odd ones forbidden. At a nonzero primary A=mu+N is invertible. Count C=BA instead. It is alternating and invariant under N, with B=C A^(-1) recovered uniquely. Now C(x,N^(2j)x)=C(N^j x,N^j x)=0, so **odd** self-moments are free. As in the nilpotent count, the paired chain generators contribute L=sum_(i<h) min(l_i,l_h) free cross-moments and nonsingularity is exactly nonsingularity of each equal-length top block. The top exponent j-1 is even for odd j, and therefore the nonzero primary requires alternating top blocks at precisely those odd lengths. The total extra dimension of the free self moments is (n_p-o_p)/2 rather than (n_p+o_p)/2. Dividing the form counts by the local module centralizer gives the first product.

To return to the prescribed dot product one must subtract the forms B which are themselves alternating. In that case both B and BA are alternating, so all moments B(x,A^j x) vanish by the even/odd congruence argument. After extension to the primary field this is equivalent to vanishing of every self moment in N; at a nonzero primary it is equivalent for C as well because A and A^(-1) are polynomials in N over the field. Thus all primitive blocks must now be alternating. This yields the second product: alternation of B is a single global condition, not a separate local prohibition. Finally divide by the dot-product orbit as in the nilpotent case, giving the prefactor. The group order calculations use the same symplectic/orthogonal formulas over each even field.

The classification of adjacency-square Jordan types follows by summing this mass over shapes whose blocks split into the two half-length chains on squaring (the irreducible p does not change by Frobenius). The formula is a probability law on those types, not a root test for a specified target in a fixed basis.

## Number of distinct adjacency types

Let F(y)=(1-y)/(1-2y), the generating function for monic F2 polynomials with nonzero constant. The ordinary series for the number of types, including dimension zero, is
```
 product_(j odd)(1-x^j)^(-1) * product_(j>=1)(1-x^(4j))^(-1)
   * product_(j>=1) F(x^(2j)) * product_(j odd) F(x^(2j))
 - F(x^2) + 1.
```
The first two factors count the zero-primary parity rule. At a nonzero primary, even lengths are unrestricted, while odd lengths are paired; unique factorization sums their irreducibles into the two F products. Subtract the invertible semisimple shapes, and restore the empty dimension. The sequence through order six is 1,1,2,4,9,14,29.

## Replay

The routine compares every rational canonical type through order six against all labeled graphs. It tests zero probabilities, nonzero counts, and the total at each order.

```js
const deg=p=>31-Math.clz32(p);
function rem(p,f){while(p&&deg(p)>=deg(f))p^=f<<(deg(p)-deg(f));return p;}
function irreducibles(n){
 const L=[];
 for(let p=2;p<1<<(n+1);p++){
  if(deg(p)>n)break;
  if(!L.some(f=>2*deg(f)<=deg(p)&&rem(p,f)===0))L.push(p);
 }
 return L;
}
function product(A,B){return A.map(a=>{let z=0;for(let i=0;i<B.length;i++)if(a>>i&1)z^=B[i];return z;});}
function rank(A){A=A.slice();let r=0;for(let j=0;j<A.length;j++){let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;}return r;}
function evalp(A,p){
 let Q=A.map((_,j)=>1<<j);
 for(let i=deg(p)-1;i>=0;i--){Q=product(Q,A);if(p>>i&1)for(let j=0;j<Q.length;j++)Q[j]^=1<<j;}
 return Q;
}
function data(A,P){
 const n=A.length,T=[];let taken=0;
 for(const p of P){
  const e=deg(p), B=evalp(A,p);let Q=B,t=n-rank(Q);if(!t)continue;
  let del=[t/e];
  for(let k=2;;k++){Q=product(Q,B);const u=n-rank(Q);del.push((u-t)/e);if(u===t)break;t=u;}
  let m=del.slice(0,-1).map((x,i)=>x-del[i+1]);T.push(p+':'+m.join(','));taken+=t;if(taken===n)break;
 }
 return T.join(';');
}

const pow=(q,k)=>q**BigInt(k);
function gl(q,n){let a=1n;for(let i=0;i<n;i++)a*=pow(q,n)-pow(q,i);return a;}
function sp(q,n){let a=pow(q,(n/2)**2);for(let i=1;i<=n/2;i++)a*=pow(q,2*i)-1n;return a;}
function ort(q,n){if(!n)return 1n;return n%2?sp(q,n-1):pow(q,n-1)*sp(q,n-2);}
function alt(q,n){return n%2?0n:gl(q,n)/sp(q,n);}
function sym(q,n){return n?gl(q,n)/ort(q,n)+alt(q,n):1n;}
function formula(T,n){
 let D=1n,F=1n,U=1n;
 for(const [p,a] of T){
  const q=pow(2n,deg(p));let N=0,L=0,E=0,V=1n,W=1n,b=0,u=0,g=1n,h=0;
  for(let i=0;i<a.length;i++){
   const m=a[i],l=i+1, free=p===2?l%2:1-l%2;
   if(!free&&m%2)return 0n;
   N+=m*l;L+=l*m*(m-1)/2;h+=m*m;E+=(p===2?Math.ceil(l/2):l>>1)*m;
   for(let j=0;j<i;j++)L+=m*a[j]*(j+1);
   b+=m*(m-1)/2;u+=m*(m-1)/2+free*m;
   V*=free?sym(q,m):alt(q,m);W*=alt(q,m);g*=gl(q,m);
  }
  F*=pow(q,L+E-u)*V;U*=pow(q,L-b)*W;D*=pow(q,N+2*L-h)*g;
 }
 return ort(2n,n)*(F-U)/D;
}
for(let n=1;n<=6;n++){
 const P=irreducibles(n),pairs=[],seen=new Map();
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let z=0;z<1<<pairs.length;z++){
  const A=Array(n).fill(0);
  pairs.forEach(([i,j],k)=>{if(z>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
  const k=data(A,P);seen.set(k,(seen.get(k)||0n)+1n);
 }
 let total=0n,m=0;
 function rec(i,left,A){
   if(!left){
    const k=A.map(([p,a])=>p+':'+a.join(',')).join(';'),N=formula(A,n);
    if((seen.get(k)||0n)!==N)throw Error(JSON.stringify({n,k,actual:String(seen.get(k)),pred:String(N)}));
    total+=N;if(N)m++;return;
   }
   if(i>=P.length)return;
   const p=P[i],e=deg(p),a=Array(left/e|0).fill(0);
   rec(i+1,left,A);
   function part(j,k){
    if(j===a.length){if(k!==left){const b=a.slice();while(!b.at(-1))b.pop();rec(i+1,k,[...A,[p,b]]);}return;}
    for(let t=0;(j+1)*e*t<=k;t++){a[j]=t;part(j+1,k-(j+1)*e*t);}
   }
   part(0,left);
 }
 rec(0,n,[]);
 if(total!==(1n<<BigInt(pairs.length))||m!==seen.size)throw Error('total');
 console.log({n,similarityTypes:m,labeledGraphs:String(total)});
}
```
