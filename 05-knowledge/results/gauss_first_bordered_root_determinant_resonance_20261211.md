# The first genuine resonance of a bordered square-root determinant

The [prime-sized no-resonance result](https://github.com/eliottcassidy2000/math/commit/43d4b46c47) has a sharp larger boundary. For an odd prime p, let the two node axes lie in residue balls of depths s_x,s_y≥1, and write L=s_x+s_y. Absorb their centers into a unit R with a chosen unit square root. Consider the n-by-n matrix Q with entries on the common branch sqrt(R+x_i+y_j), with x_i∈p^s_x Z_p, y_j∈p^s_y Z_p and the nodes distinct on each axis. Separable signs are harmless.

The first size at which the normalized principal determinant can cancel is

    N = p^L  (p≥5),     N = 3^(L+1)  (p=3).

In particular with one digit of clustering on each axis, the first resonance at five is at size 25, not five; at three it is at 27, not nine. The resonance is a single linear condition in either set of chart variables after the other is fixed. Arbitrary finite extra charges are attainable at this size, and a distinct-node p-adic grid can have determinant zero. This last statement is p-adic, not a construction of an integer square-sum grid.

## Rank-one series after the right change of variables

Put a_i=−x_i/R, b_j=−y_j/R, and use Möbius variables z_i=a_i/(1−a_i), w_j=b_j/(1−b_j). The exact identity

    1−a_i−b_j = (1−a_i)(1−b_j)(1−z_i w_j)

allows row and column square roots to be removed as units. The resulting kernel is Σ_(r≥0) d_r z_i^r w_j^r, where d_r=(−1/2)_r/r! are coefficients of sqrt(1−t). Write z_i=p^s_x T_i, w_j=p^s_y U_j. Divide the determinant of the stripped matrix by V(z)V(w)∏_(0≤j<n)d_j and call the quotient H(T,U); V denotes a spatial Vandermonde in the displayed order. The Möbius map preserves the valuations of differences of original nodes; all stripped factors are units.

Cauchy–Binet expresses H as a sum indexed by increasing n-tuples I of nonnegative integers. The principal I={0,...,n−1} contributes 1. Each other term is

    p^(Lδ) (∏_(i∈I)d_i / ∏_(0≤j<n)d_j) s_λ(T)s_λ(U),

where δ=ΣI−n(n−1)/2 and λ is the partition whose parts are the increments from {0,...,n−1}, read backwards. The two Schur polynomials are simply the two alternating monomial determinants divided by their respective Vandermondes, then evaluated in the scaled variables. In particular they have integral coefficients. The unique δ=1 term has both Schur factors equal to the coordinate sum.

## Why every earlier size is stable

For j≥1, d_j=−binom(2j,j)/((2j−1)4^j) is p-integral, and its valuation is at most the number of base-p digits of j, by the carry count for the central binomial coefficient. Also d_0=1. Compare each nonprincipal tuple with the principal one by matching removed indices j<n to inserted indices i≥n. A match costs

    L(i−j)+v_p(d_i)−v_p(d_j).

For p≥5 and n≤N one has v_p(d_j)≤L for j<n. For p=3 and n≤N one has v_3(d_j)≤L+1. Thus every match of distance at least two strictly raises valuation, since L≥2. A match of distance one can only be the boundary swap n−1→n; its cost is

    L + v_p(2n−3) − v_p(n).

For p≥5 this is positive for all n<N and zero at N=p^L. For p=3, if v_3(n)=0 the middle valuation is zero, if v_3(n)=1 the middle valuation is at least one (for integer n), and if v_3(n)≥2 the middle valuation is exactly one. Hence the same conclusion holds with N=3^(L+1). This exhausts the possibilities, even with several simultaneous swaps. The expansion is a convergent restricted power series for H throughout n≤N: the Schur terms are integral and their scaled coefficient valuations tend to infinity with δ (the denominator from the principal product is fixed).

Consequently n<N has v_p(det Q)=v_p(V(x)V(y))+Σ_(j<n)v_p(d_j) uniformly. At n=N the exact first normalized digit is

    H(T,U) ≡ 1 + c_p (ΣT_i)(ΣU_j) mod p,
    c_p = −3/2 mod p (p≥5),  −1/2 mod 3 (p=3).

Indeed the additional coefficient is p^L d_N/d_(N−1)=p^L(N−3/2)/N.

## Lifting the first resonance

If the other axis has nonzero ΣU_j mod p, the restricted series H in one T-coordinate has difference quotient congruent to c_p ΣU_j mod p everywhere, so it is an isometry (with a unit slope), and the one resonant residue lifts uniquely through every power of p. Each successive digit of that coordinate can either hit or miss the lifted resonance, giving every exact extra valuation. The coordinate may be chosen distinct from all other nodes; for example choose all the other T-coordinates distinct in residue zero, then the unique resonant coordinate has nonzero residue. Inversion of the same Möbius chart gives actual distinct p-adic nodes. This makes the source of the lost determinant digit explicit rather than conditioning on a generic top Taylor block.

## Exact replay

164,976 exact boundary and competing-coefficient checks across seven odd primes and four depth sums. The code compares direct recurrence valuations with those needed for the boundary swap test.

```js
function replay(){
const v=(x,p)=>{let k=0;while(x%p===0){x/=p;k++}return k};
let tests=0;
for(const p of [3,5,7,11,13,17,19])for(let L=2;L<=5;L++){
 const N=p**(L+(p===3?1:0)), umax=Math.min(N+4,100000);
 const D=[0];for(let r=1;r<=umax;r++)D.push(D[r-1]+v(2*r-3,p)-v(r,p));
 const val=j=>{if(j<=umax)return D[j];let x=j,c=0,k=0;
 while(x||c){c=+(2*(x%p)+c>=p);k+=c;x=Math.floor(x/p)}
 return k-v(2*j-1,p)};
 for(const n of new Set([1,2,3,...Array.from({length:300},(_,i)=>1+Math.floor((N-1)*i/300)),N-2,N-1,N])){
  for(let j=Math.max(0,n-4);j<n;j++)for(let i=n;i<=n+5;i++){
   const d=L*(i-j)+val(i)-val(j);
   if(d<0||(d===0)!==(n===N&&i===n&&j===n-1))throw Error([p,L,n,i,j,d]);tests++
  }
 }
}
return tests
}
console.log(replay());
```

### Direct determinant check

Eighteen original square-root matrices at p=3,5,7, with three actual cancellations at the predicted first boundary. No Schur expansion is used in this replay.

```js
function run(){
const mod=(a,b)=>(a%b+b)%b;
function inv(a,m){let x=0n,y=1n,b=m;a=mod(a,m);while(a){let q=b/a;[b,a]=[a,b%a];[x,y]=[y,x-q*y]}if(b!==1n)throw Error("inverse");return mod(x,m)}
function mul(A,B,p){return [A[0]+B[0],mod(A[1]*B[1],p)]}
function split(a,p){if(!a)throw Error("zero");let v=0;while(a%p===0n){a/=p;v++}return [v,a]}
function det(A,p,m,K){let h=[0,1n];for(let j=0;j<A.length;j++){
 let pick=-1,v=K;for(let i=j;i<A.length;i++)if(A[i][j]){let w=split(A[i][j],p)[0];if(w<v){v=w;pick=i;if(!v)break}}
 if(pick<0||h[0]+v>=K)return null;if(pick!==j){[A[pick],A[j]]=[A[j],A[pick]];h[1]=mod(-h[1],p)}
 let d=p**BigInt(v),u=A[j][j]/d,ui=inv(u,m);h=mul(h,[v,u],p);
 for(let i=j+1;i<A.length;i++){let r=mod(A[i][j]/d*ui,m);for(let l=j+1;l<A.length;l++)A[i][l]=mod(A[i][l]-r*A[j][l],m);}
 }return h}
function check(P,n,kind){
 const p=BigInt(P),s=1,step=p, H=P===3?3:2, N=P**H;
 const c=P===3?mod(-inv(2n,p),p):mod(-3n*inv(2n,p),p);
 const X=Array.from({length:n},(_,i)=>step*BigInt(i)),Y=X.slice();
 // Shift the final nodes by small increments, not touching previous nodes.
 if(kind){X[n-1]+=step;Y[n-1]+=step*BigInt(kind);}
 let base=[0,1n],d=[0,1n];
 for(let k=1;k<n;k++){
  const [a,b]=split(2n*BigInt(k)-3n,p),[f,g]=split(2n*BigInt(k),p);
  d=mul(d,[a-f,b*inv(g,p)],p);base=mul(base,d,p)
 }
 for(let j=0;j<n;j++)for(let i=0;i<j;i++)base=mul(base,mul(split(X[j]-X[i],p),split(Y[j]-Y[i],p),p),p);
 const K=base[0]+1,m=p**BigInt(K);
 let cache=new Map();
 function root(d){if(cache.has(d))return cache.get(d);let x=1n;for(let a=1;a<K;a*=2){let M=p**BigInt(Math.min(2*a,K));x=mod((x+(1n+d)*inv(x,M))*((M+1n)/2n),M)}cache.set(d,x);return x}
 const A=X.map(x=>Y.map(y=>root(x+y)));
 const delta=mod(1n+(n===N?c*X.reduce((s,k)=>s+k/step,0n)*Y.reduce((s,k)=>s+k/step,0n):0n),p);
 const hit=det(A,p,m,K),norm=hit?mod(hit[1]*inv(base[1],p),p):0n;
 if((hit&&hit[0]!==base[0])||norm!==delta)throw Error([P,n,kind,base,hit,delta,norm]);
 return [P,n,kind,base[0],Number(delta)];
}
let out=[];
for(const [p,N] of [[3,27],[5,25],[7,49]])for(const [n,k] of [[N-1,1],[N,0],[N,1],[N,2],[N,3],[N,4]])out.push(check(p,n,k));
return out
}
console.log(run());
```
