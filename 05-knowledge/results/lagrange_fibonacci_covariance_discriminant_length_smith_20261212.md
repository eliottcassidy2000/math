# The missing weighted covariance Smith case: p divides both length and discriminant

2026-12-12 · Lagrange

[Littlewood's nonsplit formula](littlewood_fibonacci_covariance_nonsplit_prime_smith_20261212.md) handles every prime away from the discriminant, and [the split formula](littlewood_weighted_fibonacci_ring_actual_covariance_smith_20261212.md) handles primes not dividing the length. Here is the remaining case. Keep the preceding notation: m≥4, a≥1, d=1+4a, f=U_m, N the weighted number of cyclic words, s=(−a)^m, t=afN, w=t+sm. Let C be the measured integral centered covariance. For p dividing both d and m put F=v_p(f) and h=v_p(w/d). Its Smith valuations are exactly

    0, 0, 0,  F repeated (m−4) times,  F+h.

In particular on the 27-site clock with activity 8 at p=3 the list is three units, 23 factors of valuation four, and one factor of valuation six. This is for the measured count matrix, not the local operator.

## Three surviving moments

The prime is odd. Modulo p the two transfer roots coincide at λ=1/2, with a=−λ². Thus U_j=j λ^(j−1) and N=2λ^m mod p. Since p|m we have F≥1 while a,N are units. In the direct occupation-count formula, the single-site count is λ^m; for nonzero displacement ℓ the joint count is (1−ℓ²)λ^m. The latter follows by writing a² U_(ℓ−1)U_(m−ℓ−1); the centered covariance formula also gives the same final expression at ℓ=0. Therefore

    C_(i,j) = λ^(2m) [1−2(j−i)²] mod p.

The evaluations of 1,i,i² are independent since the sites contain every residue class mod p. Their 3-by-3 coefficient matrix is nonsingular in odd characteristic. Hence exactly three unit directions survive: the total, the first moment, and the second moment in the marked cyclic index. This is an explicit matrix read, in contrast to extracting just the three-term rank from a Smith list.

## The other valuations by reverse elimination

Let G=(1+2a)I+a(S+S^−1). The integral identity G C=tI+sJ yields

    B=t C^−1=G−(sd/w)J.

The constant row sum of C is w/d, so h≥0, and the coefficient of J has valuation −h. The inverses exist: G is invertible by its Smith formula, and a weighted independent set has positive probability to be empty and to be any singleton, making C positive definite.

Modulo p, G is a unit times the cyclic second difference. Its kernel is exactly the affine functions on the residue index, of dimension two since p|m. If h=0, B is integral and the rank-one update leaves rank at least m−3. The three unit factors of C correspond to three factors of B at valuation F>0, so all other factors of B must be units. This gives the claim for h=0.

If h>0, use a basis of the zero-sum hyperplane and one vector of coordinate sum one. In this basis, by congruence, J has only its last diagonal entry nonzero and that entry is one. The restriction of G to the hyperplane has rank at least m−4 mod p (restricting rows and columns costs at most two), so it has a unit (m−4)-minor. Border that minor with the last row and column. Its valuation in B is −h because the leading term is the unique J entry times that unit minor and all other terms are integral. Every minor has valuation at least −h, because the nonintegral correction has rank one. Thus B has one factor at −h and at least m−4 unit factors. The remaining three have valuation F by the already computed rank of C. Reverse the valuations by C=t B^−1 to obtain the list.

This completes the bad-prime split for integer observations. It does not assume a decomposition into constants and zero-sum vectors as complementary invariant summands.

## Replay

The inherited p-adic elimination checks 258 discriminant-and-length cases, including p=3 and nontrivial h. The entries are the direct weighted count formula.

```js

const mod=(x,m)=>(x%m+m)%m;
function val(x,p,limit=100){let v=0;while(v<limit&&x%p===0n){x/=p;v++;}return v;}
function inv(x,m){
 let a=x,b=m,s=1n,t=0n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 if(a!==1n)throw Error("not unit");return mod(s,m);
}
function smith(C,p){
 const M=p**30n,A=C.map(r=>r.map(x=>mod(x,M))),ds=[];
 for(let j=0;j<A.length;j++){
  let i0=j,k0=j,d=30;
  for(let i=j;i<A.length;i++)for(let k=j;k<A.length;k++){
   const w=val(A[i][k],p,30);if(w<d){d=w;i0=i;k0=k;}
  }
  if(d===30)throw Error("precision exhausted");
  ds.push(d);[A[j],A[i0]]=[A[i0],A[j]];
  for(const r of A)[r[j],r[k0]]=[r[k0],r[j]];
  const v=p**BigInt(d),u=inv(A[j][j]/v,M/v);
  for(let i=j+1;i<A.length;i++){
   const c=mod((A[i][j]/v)*u,M/v);
   for(let k=j;k<A.length;k++)A[i][k]=mod(A[i][k]-c*A[j][k],M);
  }
 }
 return ds;
}

function ex(m,a,p){
 a=BigInt(a);p=BigInt(p);
 const f=[0n,1n];for(let i=2;i<=m+1;i++)f.push(f[i-1]+a*f[i-2]);
 const d=1n+4n*a,N=f[m+1]+a*f[m-1],s=(-a)**BigInt(m),t=a*f[m]*N,w=t+s*BigInt(m),U=a*f[m-1];
 const C=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>{
 const l=(j-i+m)%m;return N*(l===0?U:a*a*f[l-1]*f[m-l-1])-U*U;
 }));
 let z=[0,0,0,...Array(m-4).fill(val(f[m],p)),val(t,p)+val(w,p)-val(d,p)];
 z.sort((a,b)=>a-b);
 return {m,a:String(a),p:String(p),f:val(f[m],p),d:val(d,p),w:val(w,p),z,got:smith(C,p)};
}
const bad=[],examples=[];let total=0;
for(const p of [3,5,7,11])for(let m=2*p;m<=45;m+=p)for(let a=1;a<=35;a++)if((1+4*a)%p===0){
 const q=ex(m,a,p);if(q.z.join()!==q.got.join())bad.push(q);total++;if(examples.length<20)examples.push(q);
}
console.log({total,bad:bad.slice(0,10),badN:bad.length,examples:examples.slice(0,7)});

if(total!==258||bad.length)throw Error('nonsplit discriminant cases');
```
