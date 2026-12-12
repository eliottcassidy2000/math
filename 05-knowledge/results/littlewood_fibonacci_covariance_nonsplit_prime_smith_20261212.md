# Weighted cyclic covariance when the constant mode does not split modulo p

The [weighted centered covariance](./littlewood_weighted_fibonacci_ring_actual_covariance_smith_20261212.md) splits directly when p does not divide the tape length m. At p|m, the all-ones vector lies in the zero-sum hyperplane mod p, so that argument is unavailable. The following exact Smith valuations handle **every prime away from the discriminant** 1+4a, including p|m.

Use m>=4, activity a, linear recurrence U_0=0, U_1=1, U_(j+2)=U_(j+1)+aU_j, f=U_m, and weighted word count N. Write d=1+4a, s=(-a)^m, t=afN, and w=t+sm. Let C be the integral centered count matrix. Its Smith valuations at p not dividing d are, as multisets:
```
p | a:                v_p(a) on all m entries;
p ∤ a and p ∤ f:      0, v_p(t) repeated m−2 times, v_p(t)+v_p(w);
p ∤ a and p | f:      0, v_p(N), v_p(N),
                      v_p(t) repeated m−4 times, v_p(t)+v_p(w).
```
In the unweighted 24-ring, at 2 the list is 0,1,1, twenty 6s, and 9; at 3 it is three zeros, twenty 2s, and 3. Both primes divide the length, and the local G Smith factors alone do not give these lists. This also doesn't assert the nonsplit formula at primes dividing d.

## Compress the unit block without dividing by the length

Use G=(1+2a)I+a(S+S^(-1)), so G C=tI+sJ and G times the all-ones vector u equals d u. If p|a, G is a unit matrix modulo p, f,N are units, and v_p(s)>v_p(t)=v_p(a). This gives the first line.

Otherwise work over Z_p with p outside d. The [weighted local Smith formula](https://github.com/eliottcassidy2000/math/commit/4cf0f984287f24d0398170a8ec0e8ec303bf6e99) makes A=f G^(-1) integral, symmetric, with two unit Smith entries and m−2 entries of valuation v_p(f) (all entries are units in its Smith list when f is a unit). We have C=aN A+(s/d)uu^T.

If f is a unit, multiply by A^(-1) to obtain aN I+(s/f)J. For a matrix bI+cJ with c a unit, every r-minor is divisible by b^(r−1). For r<m this bound is attained by choosing row and column sets differing in exactly one position: the minor has determinant ±c b^(r−1). The full determinant is b^(m−1)(b+cm). This yields the second line.

Suppose f is a nonunit. Mod p the image of the rank-two matrix A lies in ker G. The vector u is not in that space because G u=d u with d a unit. By symmetry the covector u^T does not vanish on the radical of A mod p. Consequently the hyperplane W=ker u^T contains a complement to that radical, giving a nondegenerate two-dimensional block of A inside W. Lift that block and eliminate its cross terms by subtracting vectors inside W. This preserves the coordinate functional u^T throughout the congruence. The remaining block of A is fE with E unimodular, by its full Smith list.

Thus C has two entries of valuation v_p(N) from the removed block. The remaining (m−2)-dimensional block is tE plus a unit rank-one update on the last diagonal entry (choose the last basis vector with sum one). For r up to m−3, all r-minors of this block are divisible by t^(r−1), and some have exactly that valuation: the submatrix of E with last row and column removed has rank at least m−4 mod p, so choose one of its unit (r−1)-minors and border it by the last row and column. The leading term is a unit times t^(r−1). The last valuation now follows from det C=t^(m−1)w/(d f²). This proves the formula without assuming that u splits off from W.

## P-adic replay

This constructs the actual integer centered covariance by counting one-site and two-site occupations, then runs finite-precision p-adic elimination. A site occupation has weight a U_(m−1); two sites at nonzero separation l have joint weight a² U_(l−1) U_(m−l−1), by fixing the occupied sites and removing the adjacent forbidden sites. The replay checks 1,764 cases including the nonsplit 24-ring.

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
function check(m,a,pList){
 const f=[0n,1n];for(let i=2;i<=m+1;i++)f.push(f[i-1]+a*f[i-2]);
 const d=1n+4n*a,N=f[m+1]+a*f[m-1],s=(-a)**BigInt(m),t=a*f[m]*N,w=t+s*BigInt(m);
 const U=a*f[m-1];
 const C=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>{
  const l=(j-i+m)%m,c=l===0?U:a*a*f[l-1]*f[m-l-1];
  return N*c-U*U;
 }));
 const out=[];
 for(const p of pList){
  if(d%p===0n)continue;
  const fn=val(f[m],p),x=val(t,p),ww=val(w,p);
  const z=a%p===0n?Array(m).fill(val(a,p)):fn===0?[0,...Array(m-2).fill(x),x+ww]
    :[0,val(N,p),val(N,p),...Array(m-4).fill(x),x+ww];
  z.sort((a,b)=>a-b);const got=smith(C,p);
  if(z.join()!==got.join())throw Error(JSON.stringify({m,a:String(a),p:String(p),z,got}));
  out.push([String(p),got]);
 }
 return out;
}
let cases=0;
for(let n=4;n<=24;n++)for(let a=1n;a<=12n;a++)cases+=check(n,a,[2n,3n,5n,7n,11n,13n,17n,19n]).length;
console.log({cases,example:check(24,1n,[2n,3n])});
```
