# One extra p-adic digit usually removes the marked orbit alias

The [four-point exception census](https://github.com/eliottcassidy2000/math/blob/2bad5dc536b141ead54f0390873c7b0978c8896a/research/chebotarev-marked-orbit-four-point-exceptions-orders-5-through-23.md) identifies characteristics where four named times cannot distinguish two inverse multiplier classes. Here the modulus precision is increased while keeping those **same named times**. The sharp universal precision for prime order ℓ≤31, ℓ≥5 and residue characteristic p≠ℓ is:

- **One digit** when p is not an exceptional characteristic.
- **Two digits** at all exceptional characteristics except the five pairs below.
- **Three digits** at (ℓ,p)=(17,2), (29,17), (29,59), (31,2), (31,5). In each case some quartet still aliases modulo p², but no quartet aliases modulo p³.

In particular the order-11 / characteristic-23 and order-13 / characteristic-5 aliases vanish at the next digit. Order 23, characteristic 47 is a trap for the norm-only bound: some norms have weight four at 47, but this consists of *two distinct inverse packets*, each at valuation one. There is no two-digit alias at that pair. The same warning applies to (29,463) and (31,61).

## Carrier and meaning

Use an unramified characteristic-zero DVR with residue characteristic p (or extend it unramified to contain a primitive ℓth root ζ), with named orbit times j modulo ℓ. The observations are projective points (g(ζ^{b j})) modulo p^h with (g) an invertible integral projective chart and b nonzero modulo ℓ. Recovery is up to b↔−b. On any selected set of times the honest points have pairwise distinct reductions. The claim concerns available marked projective observations, not deriving them from splitting data or improving analytic Chebotarev inputs.

At the indicated precision, any four distinct slots identify the class, hence any fixed (2e+4) distinct slots correct (e) arbitrarily wrong reports when (2e+4≤ℓ). Fewer fixed distinct slots cannot guarantee this: different classes can be made to match any three slots by an integral projectivity, and the mismatches among at most (2e+3) reports can be divided between two candidate explanations. The determinant reduction below uses the four-frequency viewpoint of [Tao's prime Fourier-minor theorem](https://arxiv.org/abs/math/0308286); the new calculation is at the exceptional prime powers, where the characteristic-zero theorem alone does not decide the precision.

## Exact norm-to-local-precision rule

After absorbing the first multiplier into ζ, write the second relative multiplier as a≠0,±1. The determinant for a quartet R on columns (0,1,a,a+1) is
```
D_R,a(ζ) = det[1, ζ^j, ζ^(aj), ζ^((a+1)j)]_(j∈R).
```
It is, up to sign, the cross-multiplied difference of cross ratios. All denominator differences are units; matching three points gives a unique integral projectivity, and the fourth matches modulo p^h if and only if the determinant vanishes there. Translating R multiplies by a unit and dilating R Galois-conjugates the determinant, so affine quartet representatives suffice for a universal precision bound. Inverting ζ reverses the four columns (two swaps) up to row monomials; thus it preserves the valuation.

Let r be the order of p in ((ℤ/ℓ)^×/{±1}). Frobenius and inversion act on primitive residue roots in packets of size (2r), and all roots of a packet have equal valuation on D. Since p≠ℓ the cyclotomic polynomial is separable mod p. Let (s=v_p(|N(D)|)) and (d=deg gcd(Dmod p,Phi_ℓmod p)). The norm exponent s sums the valuations of all primitive residue roots, and d counts the roots with positive valuation. In the exact replay every nonzero s is (2r) or (4r). If s=d, every contact is simple. Otherwise s=4r,d=2r, so the single offending packet has exact valuation two. This is an arithmetic version of separating an exact tie from a finite jet, as in the [tie atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/analytic-quota-ties-finite-intersection-jet.md).

Witness quartets and relative multipliers for the five double contacts, over a suitable unramified coefficient ring:
```
ℓ    p    a    R
17   2    4    0,1,3,15
29   17   12   0,1,2,13
29   59   5    0,1,4,26
31   2    11   0,1,3,29
31   5    4    0,1,5,25
```
The possible prime divisors are read from the exact cyclotomic norm by an integer multiplication matrix. Bareiss is used only on integer matrices. The norm factor ℓ⁶ is stripped off before processing other primes. This does not treat the wild case p=ℓ.

## Replay (JavaScript)

```js
function run(L){
const P=L-1,  perm=(a)=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(([v,s])=>[[x,...v],s*(i%2?-1:1)])):[[[],1]];
const perms=perm([0,1,2,3]);
function bare(A){let s=1n,prev=1n;for(let k=0;k<A.length-1;k++){if(!A[k][k]){let j=k+1;while(j<A.length&&!A[j][k])j++;if(j===A.length)return 0n;[A[k],A[j]]=[A[j],A[k]];s=-s;}
let p=A[k][k];for(let i=k+1;i<A.length;i++){for(let j=k+1;j<A.length;j++)A[i][j]=(p*A[i][j]-A[i][k]*A[k][j])/prev;A[i][k]=0n;}prev=p;}let z=s*A.at(-1).at(-1);return z<0n?-z:z;}
const deg=(f,p,g)=>{
 const mod=x=>(x%p+p)%p,trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 let A=f.slice(),B=trim(Array.from(g,mod));while(B.length){let t=1;while((t*B.at(-1))%p!==1)t++;while(A.length>=B.length){const s=A.length-B.length,v=A.at(-1)*t;for(let j=0;j<B.length;j++)A[j+s]=mod(A[j+s]-v*B[j]);trim(A);}[A,B]=[B,A];}
 return A.length-1;
};
const seen=new Set(),cache=new Map(),high=new Set(),low=new Set();
for(let a=2;a<=L-2;a++)for(let i=0;i<L;i++)for(let j=i+1;j<L;j++)for(let k=j+1;k<L;k++)for(let l=k+1;l<L;l++){
 const R=[i,j,k,l],C=[0,1,a,a+1],g=new Int16Array(L),offset=a*2**L;
 const key=R.reduce((m,t)=>m+2**t,offset);if(seen.has(key))continue;
 for(let h=1;h<L;h++)for(let t=0;t<L;t++)seen.add(R.reduce((m,j)=>m+2**((h*j+t)%L),offset));
 for(const [w,s] of perms)g[R.reduce((t,x,h)=>t+x*C[w[h]],0)%L]+=s;
 const M=Array.from({length:P},(_,r)=>Array.from({length:P},(_,c)=>BigInt(g[(r-c+L)%L]-g[(P-c+L)%L])));
 const L6=BigInt(L)**6n, n=bare(M);if(!n||n%L6)throw Error("ell norm");const m=n/L6;
 if(!cache.has(m)){
  let t=Number(m),F=[];if(!Number.isSafeInteger(t)||t%L===0)throw Error("factor");
  for(let p=2;p<=t;p+=(p===2?1:2)){if(p*p>t)p=t;if(t%p===0){
   let e=0;while(t%p===0){e++;t/=p;}
   let r=1,z=p%L;while(z!==1&&z!==L-1){z=z*p%L;r++;}
   if(e!==2*r&&e!==4*r)throw Error("larger packet");
   F.push([p,e,2*r]);}}
  cache.set(m,F);
 }
 for(const [p,e,pack] of cache.get(m)){low.add(p);
  if(e===2*pack){const d=deg(Array(L).fill(1),p,g);if(d===pack)high.add(p);else if(d!==e)throw Error("degree");}
 }
}
return [[...low].sort((x,y)=>x-y),[...high].sort((x,y)=>x-y)];
}
const expected=[[],[],[],[],[2],[],[],[17,59],[2,5]];
for(const [i,L] of [5,7,11,13,17,19,23,29,31].entries())
 if(run(L)[1].join()!==expected[i].join()) throw Error("precision table "+L);
```
