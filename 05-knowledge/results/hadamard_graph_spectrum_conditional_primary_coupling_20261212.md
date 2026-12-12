# Prescribe the half-characteristic polynomial: primary shapes then almost decouple

For a uniform labeled graph adjacency A mod two, charpoly(A)=X^epsilon f(X)^2 with deg f=m=floor(n/2), epsilon=n mod 2. The [half-polynomial law](https://github.com/eliottcassidy2000/math/commit/d8bf41291ebb9d08e82ceb9077aeb3feab61a40d) is a marginal. The [primary shape law](https://github.com/eliottcassidy2000/math/commit/c4cb826908b397f533e65c2eab423057dcbb4322) gives an exact conditional sampler:

* In odd order, after prescribing **any** f, the Jordan shapes of the irreducible primaries are independent, with the local main weights below.
* In even order, draw those primary shapes independently and reject with an explicit probability from the alternating-form correction. The **total rejection probability is exactly 4^(-m), for every prescribed f**. Thus their independent law is within 4^(-m) in total variation of the physical conditional law.

This includes polynomials supported on a prescribed small set of irreducibles, so unconditional equidistribution is not being used to control an unusual target.

## Local normalizing constants

For p of degree e write q=2^e and k=v_p(f). The size of its primary over F_q is 2k (or 2k+1 at p=X when epsilon=1). In the notation of the primary shape theorem the unnormalized main shape weight is
```
M_p = q^(-(H_p+e_p o_p)/2) / product_j P_q(floor(m_j(p)/2)),
```
with the parity restrictions from that theorem. The subtraction weight is S_p=0 unless all multiplicities are even; otherwise it is q^(-(H_p+n_p)/2) over the same denominator. Here P_q(j)=product_(i=1..j)(1-q^(-2i)). The normalization is
```
sum M_p = q^(-k)/P_q(k),
sum S_p = q^(-3k)/P_q(k)
```
except that sum S_X=0 in odd order.

For p!=X the main sum is the nilpotent mass in the Lie algebra of Sp_(2k)(q), divided by |Sp_(2k)(q)|: count the invariant alternating form C=BA as in the shape proof. The [Steinberg–Springer nilpotent count, including characteristic two](https://emis.de/ft/31911#page=4) gives q^(2k^2) matrices and hence the stated mass. For the subtraction sum, all self moments vanish. The paired-chain centralizer for shape b doubled has reciprocal q^(-k) times the GL_k(q^2) nilpotent reciprocal centralizer for b. [The ordinary nilpotent count](https://emis.de/ft/31911#page=4) then gives q^(-k)*q^(-2k)/P_q(k). This proof of the subtraction also works at p=X. At p=X the nonalternating-form mass is the [Euler nilpotence count](https://github.com/eliottcassidy2000/math/commit/835b14ddd7ca72dc5be8392999100af68db33f60) divided by the dot-product isometry group: for size 2k it is 2^(-k)/P_2(k-1), to which adding 2^(-3k)/P_2(k) gives 2^(-k)/P_2(k). For size 2k+1 the main mass is already 2^(-k)/P_2(k). The empty primary has both masses 1.

Since sum (deg p) k=m, in even order the ratio of the total products of subtraction and main masses is exactly 2^(-2m). Draw each primary using normalized M_p; for the joint draw reject with probability product S_p/M_p. This reproduces the physical shape law after normalization. Equivalently, the independent joint law is a mixture of physical and alternating-only shapes with mixing weights 1-4^(-m) and 4^(-m), proving the uniform total variation bound. In odd order the zero-primary subtraction is absent, giving exact independence.

As a consistency check, the resulting marginal in both parities is 2^(-m) P_2(m)/product_p P_q(k). The sum over monic f is one: the local series sum_k z^(e k)/P_q(k) expands as product_(j>=0) (1-(z 2^(-2j))^e)^(-1), and unique factorization over F2 gives the overall product product_(j>=0)(1-2^(1-2j)z)^(-1).

## A squarefree target leaves one visible corner

If f is squarefree, each nonzero primary independently chooses one size-two block or two simple blocks in the main law; the latter probability is exactly q^(-2). The subtraction is supported only at the corner where **all** primaries split into simple blocks. In even order with X not dividing f that corner is completely removed, and every other probability is divided by 1-4^(-m). In particular if f is irreducible and f!=X, the even-order adjacency is always cyclic with a single p^2 factor. In odd order it is cyclic with probability 1-4^(-m), because the lone zero eigenvalue is independent and simple. So the tiny total-variation correction can still make an absolute difference when asking for precisely the exceptional Jordan corner.

## Finite check

The replay checks the marginal masses against all labeled graphs through six; the [primary shape replay](https://github.com/eliottcassidy2000/math/commit/c4cb826908b397f533e65c2eab423057dcbb4322) independently checks the unnormalized conditional masses before summation.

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
function P(q,k){
 let a=1n,b=1n;for(let j=1;j<=k;j++){const d=pow(q,2*j);a*=d-1n;b*=d;}return [a,b];
}
for(let n=1;n<=6;n++){
 const m=n>>1,F=irreducibles(n),pairs=[],C=new Map();
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let z=0;z<1<<pairs.length;z++){
  const A=Array(n).fill(0);pairs.forEach(([i,j],k)=>{if(z>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
  const T=data(A,F).split(';').map(S=>{const [p,a]=S.split(':');return [+p,a.split(',').reduce((s,x,i)=>s+(i+1)*Number(x),0)];});
  const V=T.map(([p,h])=>{const e=h-(p===2?n%2:0);if(e%2)throw Error('not square');return [p,e/2];});
  const k=JSON.stringify(V.filter(([p,e])=>e));C.set(k,(C.get(k)||0n)+1n);
 }
 for(const [t,z] of C){
  const [x,y]=P(2n,m);let a=x*pow(2n,pairs.length-m),b=y;
  for(const [p,k] of JSON.parse(t)){const [l,r]=P(pow(2n,deg(p)),k);a*=r;b*=l;}
  if(a%b||a/b!==z)throw Error([n,t]);
 }
 if(C.size!==1<<m)throw Error('missing half polynomial');
 console.log({n,polynomials:C.size});
}
```
