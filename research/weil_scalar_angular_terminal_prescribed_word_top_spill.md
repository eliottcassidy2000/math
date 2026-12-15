# Exact top-layer spill for a prescribed shallow angular word

In the [terminal balanced rank-two transpose model](https://github.com/eliottcassidy2000/math/blob/05e412fa50a468d5e0dcb4448d440eb28f943ffe/research/ramanujan_angular_transpose_terminal_mixed_layer_digit.md), let the ambient depth be b, the tame weight be 1≤j≤p−2, and the relaxation h=b. Fix a nonzero primitive word on layer d<b, constant down the level-one fibers, with zero leading word on the other layers. Let α be its vector on P¹(F_p). Let R(α) be the smallest number of columns of the elementary weight-j angular matrix needed to express α with arbitrary nonzero F_p coefficients.

Then:
- Every integral lift has some top-depth coefficient of valuation at most b−d. This upper limit on the first-appearance depth is attained.
- The minimum number of **actual nonzero top-layer coefficients**, not just nonzero reductions, is exactly
```
R(α) (p−j) p^(d−1).
```
Both optima are achieved in the same lift. This strengthens the [minimum p−j for a depth-one word](https://github.com/eliottcassidy2000/math/blob/91b64b57be1cbd7812aed4f4ccadaed8b66d6697/research/ramanujan_angular_transpose_terminal_top_spill_exact.md) by pricing any shallow depth and any prescribed word. Intermediate support is not minimized here.

## Lower bound on precision and support

Use y=Nw as in the terminal theorem. Choose compatible generators and identify the paired rank-two planes by the alternating form. The top projection of y is a sum over reciprocal depths e, with term p^(e−1) times the level-e kernel F_e w_e repeated down the fibers from depth b to e. For e≥2, F_e is supported on equal parents at level e−1; on each such fiber it is the cyclic convolution A_j by the Teichmüller jth power of the coordinate difference, up to a chart unit.

Put e*=b+1−d and k=e*−1=b−d. The leading α on depth d is the elementary angular matrix applied to the level-one sums of w_(e*). Over a parent at depth e*−1, write s for the sum of w_(e*) on its p children modulo p. The degree-j coefficient in the parent polynomial A_j w_(e*) is s, up to a nonzero chart unit. Grouping these s by level-one direction gives a coefficient vector representing α. Thus at least R(α) parents have nonzero s.

On any such parent, terms from e<e* are constant and terms from e>e* vanish modulo p^(k+1). If the former constant is nonzero mod p^k, all descendants already move at an earlier digit. Otherwise the digit at k is a polynomial of degree exactly j on the p children and cannot vanish identically; it is nonzero at p−j or more children. Each child has p^(b−e*)=p^(d−1) top descendants. Both cases require at least (p−j)p^(d−1) actual corrections on that parent. Disjoint parents add their costs. This argument still applies if a different lift deliberately spills at an earlier digit.

## Exact support, not just support mod p

Start with an elementary representation of α of size R(α) and use one parent above each chosen level-one direction. Set every other w layer to zero. On a chosen parent impose the desired sum s modulo p. Take a degree-j polynomial with the required leading coefficient and j distinct roots. Choose integer representatives u of its values that vanish at those roots and sum to exactly zero: the sum is zero mod p, so adjust one nonzero entry by its negative sum.

We can realize this exact vector as A_j v with sum(v)≡s mod p. Let A_(p−1−j) be the complementary convolution. Fourier inversion on the length-p cycle gives
```
A_j A_(p−1−j) = ω(−1)^j (p I − J),
```
where J is the all-ones matrix. Modulo p, A_(p−1−j)u is constant: expanding (x−z)^(p−1−j) against the degree-j polynomial leaves only the sum of z^(p−1) and matches its leading coefficient. Set
```
v = (ω(−1)^(−j) A_(p−1−j)u + c·1)/p
```
using c to kill that constant mod p. Then v is integral, A_j v=u, and its sum is c. With the convolution convention (x−z)^j, c mod p is the leading coefficient of u; absorb the chart unit into the target if needed. These vectors give the required w_(e*) and the correct primitive word α, with no other primitive layer. Each nonzero parent contributes precisely the desired p−j child values on the full p-adic lattice; there are no unseen higher-digit corrections outside that support at the top layer.

In degree j, the columns of the elementary matrix are powers of linear forms, up to the invertible diagonal binomial factors. So R is a finite-field sparse representation problem. At p=5,j=3 the exact counts of nonzero words with R=1,2,3 are 24,240,360. At b=3,d=2 this gives exactly 10,20,30 top changes, respectively, and in every case the first forced top digit can be delayed to p^1 but no further.

## Archive routes and replay

The [graded image versus spill card](https://github.com/eliottcassidy2000/abstract-structures/commit/4b9a0a73c95468d67c796b7f4dfd5b94dc2bd180) asks to price actual, not residue-only, support. [Private arithmetic fibers](https://github.com/eliottcassidy2000/abstract-structures/commit/d30911e51b68f535c42825e1e64e108573ee8bf6) suggest a lower bound from disjoint parents with no cross-repair. The [marked divisor fiber multiplier](https://github.com/eliottcassidy2000/abstract-structures/commit/55089ad6e559b50d7e09b1bbc40f3bfdb233d80b) suggests keeping the number of lifts attached to each nonzero projected position. This is a scalar transpose result, not a Lean projective identification.

The replay checks the elementary representation counts and directly constructs one-parent exact lifts on three projective charts (including the other affine chart) across 21 parameter choices modulo high p-power precision.

```js

function ranks(p,j){
 const deg=j+1,N=p**deg;
 let dirs=Array.from({length:p+1},(_,t)=>Array.from({length:deg},(_,i)=>t===p?+(i===j):t**i%p));
 const basis=Array.from({length:N},(_,x)=>Array.from({length:deg},(_,i)=>Math.floor(x/p**i)%p));
 const gen=dirs.flatMap(v=>Array.from({length:p-1},(_,a)=>v.map(x=>x*(a+1)%p)));
 const seen=new Int8Array(N).fill(-1), Q=[0];seen[0]=0;
 for(let i=0;i<Q.length;i++){const a=Q[i];for(const v of gen){const b=v.reduce((s,x,l)=>s+((x+basis[a][l])%p)*p**l,0);if(seen[b]<0){seen[b]=seen[a]+1;Q.push(b);}}}
 const out=[];for(const d of seen)out[d]=(out[d]??0)+1;return out;
}
for(const [p,j,expected] of [[3,1,[1,8]],[5,2,[1,24,100]],[5,3,[1,24,240,360]]]){
 const out=ranks(p,j);if(String(out)!==String(expected))throw Error(JSON.stringify([p,j,out]));
}

const mod=(x,m)=>(x%m+m)%m;
function piv(p,b,d,j,dir){
 const P=BigInt(p),Q=P**10n,e=b+1-d,k=b-d,small=Q/P;
 const wrap=x=>mod(x,Q), mp=x=>Number(mod(x,P));
 const pow=(x,k)=>{let z=1n;for(;k;k>>=1n,x=wrap(x*x))if(k&1n)z=wrap(z*x);return z;};
 const eta=(x,k)=>x?pow(pow(BigInt(x),P**9n),BigInt(k)):0n;
 const parent=(dir===p?[0,1]:[1,dir]);
 const nodes=(l)=>{const n=p**l;return [...Array.from({length:n},(_,x)=>[1,x]),...Array.from({length:n/p},(_,x)=>[p*x,1])];};
 const child=(x)=>dir===p?[p**(e-1)*x,1]:[1,dir+p**(e-1)*x];
 const u=Array.from({length:p},(_,x)=>BigInt(mp(Array.from({length:j},(_,i)=>x-i).reduce((s,t)=>s*BigInt(t),1n))));
 u[p-1]-=u.reduce((a,b)=>a+b,0n);
 const A=(k,z)=>z.map((_,x)=>wrap(z.reduce((s,y,i)=>s+eta((x-i+p)%p,k)*y,0n)));
 const av=A(p-1-j,u).map(x=>wrap(x*eta(p-1,j)));
 const c=BigInt(mp(-av[0]));
 const w=av.map(x=>{if((x+c)%P)throw Error("nonconstant complementary read");return (x+c)/P;});
 if(!c||A(j,w).some((z,i)=>mod(z-u[i],small)!==0n))throw Error("integral leaf lift "+[p,b,d,j,dir]);
 const Y=[];
 for(let l=1;l<=b;l++){const t=l+e-b,M=BigInt(p)**BigInt(Math.max(1,t));
  Y[l]=nodes(l).map(x=>t<=0?0n:mod(P**BigInt(t-1)*w.reduce((s,y,i)=>{
   const v=child(i),z=mod(BigInt(v[0]*x[1]-v[1]*x[0]),M);
   return z%(M/P)?s:s+eta(Number(z/(M/P)),j)*y;
  },0n),small));
 }
 const expect=nodes(d).map(x=>mp(eta((parent[0]*x[1]-parent[1]*x[0]+p*(p**d))%p,j)*c));
 if(String(Y[d].map(mp))!==String(expect) || Y.some((v,l)=>l!==d&&v.some(x=>x%P)))throw Error("leading code");
 const top=Y[b].filter(Boolean);
 if(top.length!==(p-j)*p**(d-1)||top.some(z=>z%P**BigInt(k)||z%P**BigInt(k+1)===0n))throw Error("spill support "+[p,b,d,j,dir,top.length]);
}
for(const [p,b,d,j] of [[3,2,1,1],[3,3,1,1],[3,3,2,1],[5,2,1,1],[5,2,1,2],[5,3,2,3],[7,2,1,4]])
 for(const dir of [0,1,p])piv(p,b,d,j,dir);

```
