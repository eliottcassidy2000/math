# The equal-height binary count is one Frobenius interpolation gap

[Euler's equianharmonic parity clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797071790042599) is the degree-four member of a general interpolation law. For any nonzero homogeneous binary form F of degree d in characteristic p, and any q=p^h≥d−1, consider the local length
```
L(F,q)=dim k[X,Y]/(X^q,Y^q,F).
```
Choose a projective chart away from the roots, extending the coefficient field if needed, and let f(T)=F(T,1) be normalized monic of degree d. Define a to be the least possible max(deg A,deg B) for a nonzero pair with
```
A(T)+T^q B(T)=0 mod f(T).
```
Then **L(F,q)=d q − a(d−a)**. In particular a computation with polynomials of degree bounded by d, not q, suffices after reducing T^q mod f. If this is the homogeneous normal form of a scalar cover presentation, the finite generator count is L−1, removing its free augmentation. No claim is made here that an arbitrary higher-order perturbation has the same normal form.

This is a syzygy-gap calculation of the type studied by [Pedro Teixeira, *Syzygy gap fractals I*](https://www.sciencedirect.com/science/article/pii/S0021869311006028). The specific read here is the minimal-degree rational interpolant for Frobenius on the root marks, including their multiplicities.

## Proof

Field extension preserves vector-space dimension, and a linear coordinate change preserves the ideal (X^q,Y^q) by Frobenius. Dehomogenizing degree n modulo F identifies its image in k[T]/f with the evaluation space V_n of polynomials of degree ≤n, which has dimension min(n+1,d). Before degree q, the total dimension is dq−d(d−1)/2. For degree q+j with j≥0, the ambient degree has already reached dimension d, and (X^q,Y^q) has image V_j+T^q V_j. Its kernel on pairs of degree at most j is the degree-j slice of the congruence module above.

Let R=T^q mod f. Start with the polynomial-module basis (f,0), (−R,1). As long as the leading coefficient vectors in k² are dependent, cancel the leading vector of the higher-degree pair by subtracting a multiple of T times a constant times the lower-degree pair (using exactly the power needed, possibly zero). These invertible row operations strictly reduce the sum of the two maximum degrees. Once the leading vectors are independent, no multiples of the two basis elements can cancel their leading terms. Thus the two maximum degrees are a,b with a the smaller, and a+b=d because the determinant is still f up to a nonzero constant. The dimension of the kernel in degree j is then (j−a+1)_++(j−b+1)_+. The quotient dimension in degree q+j is exactly
```
(a−j−1)_+ + (b−j−1)_+,
```
where x_+=max(x,0). Summing the two triangular tails gives total dq−ab.

## Root-mark consequences and a period-three example

* For a squarefree quartic, a=1 if and only if a fractional linear map sends each root t to t^q. A degree-one congruence pair must have independent coefficient vectors (a constant ratio would not take four distinct values); no root can be a common zero of the two components. Existence is equivalent to preserving the ordered cross-ratio, hence to lambda^q=lambda. Otherwise a=2. The generator counts are 4q−4 and 4q−5 respectively, giving Euler's equianharmonic parity clock. Compare the older [four-terminal cross-ratio compression](https://github.com/eliottcassidy2000/math/blob/07634289dc8ed333921f94906e4140187f642955/05-knowledge/results/wang_hadamard_permanent_orbit_compression_20261210/PROJECTIVE-MARKS.md): the projective mark again replaces a larger matrix, but here it is a Frobenius interpolation condition.
* For exactly two distinct roots of multiplicities m,n and q≥max(m,n), Frobenius is constant on each local factor of k[T]/f. The two distinct constants turn the congruence by an invertible constant matrix into independent divisibilities by (T−t_1)^m and (T−t_2)^n. Thus the degrees are m,n and L=dq−mn. In degree four this gives 4q−3 for (3,1) and 4q−4 for (2,2), before subtracting the augmentation. For (2,1,1), a degree-one congruence pair would force A+t_0^q B identically zero at the double root t_0, then B would have to vanish at both other roots. So a=2, and L=4q−4. A pure fourth power gives L=4q for q≥4.
* A degree-six example over F_5 exhibits **three different deficits**. Take f=T(T−1)(T−2)(T³+T+1). The cubic is irreducible, so T^q mod f depends on h mod 3. In the three classes h≡1,2,0, the remainders are T^5, 3T+T²+2T³+4T⁴+T^5, and T, respectively. The reduced degrees are (3,3), (2,4), and (1,5), giving L=6q−9, 6q−8, and 6q−5. For the first remainder a reduced pair basis is (2T+4T³,2+3T+2T²+2T³), (T+T²+2T³,2+2T+2T²); for the second use (3T+3T²+T³+4T⁴,3+T), (2T+T²,1+2T+4T²). Each listed basis has independent leading vectors, satisfies the congruence, and has determinant a nonzero constant times f. The third remainder has the obvious degree-one relation.

## Exact replay

Check 860 deterministic polynomial trials against the literal graded multiplication matrices of the truncated binary algebra, including forms with repeated roots, small characteristics, and q=d−1.

```js
function check(){
 let state=42,ncase=0;
 for(const [p,q] of [[2,4],[2,8],[3,9],[5,5],[5,25],[7,7]])for(let d=1;d<=Math.min(q+1,8);d++)for(let trial=0;trial<20;trial++){
  const mod=x=>((x%p)+p)%p, inv=x=>Array.from({length:p-1},(_,i)=>i+1).find(y=>mod(x*y)===1);
  const F=Array.from({length:d},()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%p;}).concat(1);
  let R=Array(d).fill(0);R[0]=1;
  for(let i=0;i<q;i++){const h=R[d-1];R=[0,...R.slice(0,-1)].map((x,j)=>mod(x-h*F[j]));}
  const trim=A=>{while(A.length&&!A.at(-1))A.pop();return A;};
  let U=[F.slice(),[]],V=[trim(R.map(x=>mod(-x))),[1]];
  function lead(U){const i=Math.max(...U.map(A=>A.length))-1;return [i,...U.map(A=>A[i]||0)];}
  for(;;){
    let [a,s,t]=lead(U),[b,v,w]=lead(V);
    if(a<b){[U,V]=[V,U];continue;}
    if(mod(s*w-t*v))break;
    const c=v?mod(s*inv(v)):mod(t*inv(w));
    U=U.map((A,i)=>trim(Array.from({length:Math.max(A.length,V[i].length+a-b)},(_,j)=>mod((A[j]||0)-c*(V[i][j-a+b]||0)))));
  }
  const a=lead(U)[0],b=lead(V)[0];
  if(a+b!==d)throw Error("reduction degrees");
  function rank(A){let h=0;if(!A.length)return 0;for(let j=0;j<A[0].length&&h<A.length;j++){
   let i=A.findIndex((r,i)=>i>=h&&r[j]);if(i<0)continue;
   [A[i],A[h]]=[A[h],A[i]];const v=inv(A[h][j]);
   for(let i=h+1;i<A.length;i++){const c=mod(A[i][j]*v);for(let k=j;k<A[i].length;k++)A[i][k]=mod(A[i][k]-c*A[h][k]);}h++;
  }return h;}
  const idx=n=>Array.from({length:q},(_,i)=>i).filter(i=>n-i>=0&&n-i<q);
  let direct=q*q;
  for(let n=0;n+d<=2*q-2;n++)direct-=rank(idx(n+d).map(i=>idx(n).map(j=>F[i-j]||0)));
  if(direct!==d*q-a*b)throw Error(JSON.stringify({p,q,d,F,a,b,direct}));
  ncase++;
 }
 return ncase;
}
console.log(check());
```
