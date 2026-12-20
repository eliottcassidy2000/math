# The elliptic lag zero set turns into an extremal trace set on even extensions

The [lag character correlation](https://github.com/eliottcassidy2000/math/blob/0fa2e7d84a26491a3d8b926d532ff658737e7a53/research/fermat-elliptic-tournament-lag-correlation.md) gives a marked Legendre parameter λ=1−h⁻² for h≠0,±1. If C_q(h)=K(h)+q+1 denotes the centered unnormalized covariance, then C_q(h)=−q a_q(E_λ). This identity for the character sums works over every odd field; the original four-anchor tournament interpretation is in q≡3 mod 4. The even-extension results below are for the same signed character covariance, not a Paley tournament in q≡1 mod 4.

[Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/d2b90f3604f846cd739678657181945ac271032a/abstract-concepts/elliptic-tournament-centered-zero-lag-fibers.md) counted the centered-zero lag fibers, and [Hadamard](https://github.com/eliottcassidy2000/math/blob/b57acaac197745715aedc03bda0a8b661a3742cf/research/hadamard-elliptic-tournament-zero-lags-class-number-and-descent.md) independently expressed their number as 4h(−p) and proved odd-extension descent. Here is the complementary even-extension classification and a single separable polynomial recording both.

## One polynomial of degree p−1

Fix p>3, write r=(p−1)/2, and use the Deuring polynomial P_p(λ)=Σ_(i=0)^r binom(r,i)^2 λ^i (a harmless nonzero scalar relative to some conventions). Its distinct roots are the supersingular Legendre parameters. By [Auer–Top, Proposition 2.2 and Section 3](https://arxiv.org/pdf/math/0106273), every such λ is in F_(p²) and is a square there. Replacing λ by 1−λ is just a twist of the Legendre curve, so 1−λ is also a square in F_(p²). Each parameter has precisely two distinct smooth lag lifts ±1/√(1−λ), *already* in F_(p²). Thus

    W_p(H) = H^(p−1) P_p(1−H⁻²)

has degree p−1, is squarefree, and splits over F_(p²). The leading coefficient is P_p(1)=binom(p−1,r)≠0 mod p, and the constant coefficient is (−1)^r, so h=0 is not a spurious root. Values h=±1 also do not give a root because P_p(0)=1.

Write h(−p) for the imaginary quadratic class number when p≡7 mod 8. The number of linear factors over F_p is 4h(−p) in that class, zero otherwise. Indeed the lag supplies the marked point of order four and the rest of the rational two-torsion, so a trace-zero lag requires 8 | p+1. When p≡7 mod 8, [Auer–Top, Proposition 3.2](https://arxiv.org/pdf/math/0106273#page=6) gives 3h(−p) supersingular rational Legendre parameters. Euclid's generic fiber contributes eight lags per six parameters and the exceptional j=1728 fiber gives four lags per three parameters, the same factor 4/3. The remaining factors of W_p are all irreducible quadratics, therefore exactly (p−1−4h(−p))/2 in the 7 mod 8 case and (p−1)/2 otherwise.

## The same marked roots read different traces in the tower

At odd degree m, F_(p^m)∩F_(p²)=F_p, and W_p's roots in the extension are exactly its base-field roots. A supersingular curve over F_p has a_p=0 when p>3 (p divides a_p and 2√p<p). Its Frobenius eigenvalues are opposite, so the trace remains zero in every odd degree. Conversely trace zero forces supersingularity. This gives exactly the centered-zero set.

At even degree m=2k, all p−1 roots of W_p are present. Auer–Top give scalar F_(p²)-Frobenius p'=(-1)^((p−1)/2)p for the supersingular Legendre models. Hence **all p−1 lags have trace 2(p')^k**. None is centered zero; all hit the *same* Hasse endpoint. No ordinary lag can hit either endpoint: an endpoint has trace divisible by p, forcing supersingularity. There are also no centered zeros among ordinary lags. In particular over F_49 the six marked extremal lags all have trace −14, whereas over F_343 the four prime-field lags have trace zero and no new ones appear.

The [twist-transport example](https://github.com/eliottcassidy2000/math/blob/0ef22ac29382b41653accbe5ca9a535369daf9c2/research/weil-elliptic-tournament-chebyshev-trace-transport.md) reminds us that named local trace signs can differ even at the same readout parameter; here scalar Frobenius pins the sign after extension. The [named Toda period](https://github.com/eliottcassidy2000/math/blob/4ae998b6dcaafe081d56cbaf3bd011bbd7890e0b/research/toda-affine-vertex-marked-clocks-at-every-modulus.md) separates available addresses from their observed dynamical value (linear vs quadratic roots here). The [physical wheel repair](https://github.com/eliottcassidy2000/math/blob/e155b60494377728f629e4adf2f4665de9eda965/gilbreath_scale_repair_shear_20261214.md) supplies the separate membership question: a lift valid in an enlarged carrier need not descend to the original one. These are structural comparisons, not reductions to those problems. The statement is about finite-field arithmetic only, not BSD rank.

## Direct point-count replay

The replay checks the class count at every prime 5≤p≤601 using reduced quadratic forms, plus seven explicit extensions using quotient fields of degrees two and three (a monic polynomial in these degrees is irreducible iff it has no base-field root). The columns of the extension output are p,m, zero lags, extremal lags, and their common trace when present.

```js
function replay(){
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
function H(p){let h=0;for(let a=1;3*a*a<=p;a++)for(let b=-a;b<=a;b++){let z=b*b+p;if(z%(4*a))continue;let c=z/(4*a);if(c<a||((a===c||Math.abs(b)===a)&&b<0))continue;h++;}return h;}
function direct(p,n){
 const q=p**n, mod=x=>(x%p+p)%p, dig=x=>Array.from({length:n},(_,i)=>Math.floor(x/p**i)%p),enc=A=>A.reduceRight((x,y)=>p*x+mod(y),0),V=Array.from({length:q},(_,i)=>dig(i));
 let poly;
 if(n>1)for(let k=1;k<q;k++)if(V[k][0]&&Array.from({length:p},(_,x)=>mod(V[k].reduce((s,z,j)=>s+z*x**j,x**n))).every(z=>z!==0)){poly=V[k];break;}
 if(n>1&&!poly)throw Error("irreducible");
 function mul(x,y){if(n===1)return mod(x*y);let W=Array(2*n-1).fill(0);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)W[i+j]+=V[x][i]*V[y][j];
 for(let k=2*n-2;k>=n;k--)for(let i=0;i<n;i++)W[k-n+i]-=mod(W[k])*poly[i];
 return enc(W.slice(0,n));}
 const sub=(x,y)=>enc(V[x].map((v,i)=>v-V[y][i]));
 const Q=new Int8Array(q).fill(-1);Q[0]=0;for(let x=1;x<q;x++)Q[mul(x,x)]=1;
 const c=Array.from({length:q},(_,x)=>mul(x,sub(x,1)));
 let z=[],e=[];for(let l=2;l<q;l++){if(Q[sub(1,l)]!==1)continue;
 let t=0;for(let x=0;x<q;x++)t-=Q[mul(c[x],sub(x,l))];
 if(!t)z.push(l);if(n%2===0&&Math.abs(t)===2*p**(n/2))e.push([l,t]);
 }
 return {z,e};
}
let primeCases=0,out=[];
for(let p=5;p<=601;p+=2)if(prime(p)){
 const labels=direct(p,1).z,num=2*labels.length,expect=p%8===7?4*H(p):0;
 if(num!==expect)throw Error("class count "+p);primeCases++;
}
for(const [p,n] of [[5,2],[7,2],[7,3],[11,2],[11,3],[23,2],[31,2]]){
 const {z:actual,e}=direct(p,n),expected=n%2?direct(p,1).z:[];
 if(actual.join()!==expected.join())throw Error("field "+p+"/"+n);
 if(n%2===0&&(e.length!==(p-1)/2||e.some(([,t])=>t!==2*((p%4===1?p:-p)**(n/2)))))throw Error("extremal "+JSON.stringify([p,n,e]));
 out.push([p,n,actual.length*2,e.length*2,e[0]?.[1]??null]);
}
return {primeCases,out};
}
const r=replay(),expected={"primeCases":108,"out":[[5,2,0,4,10],[7,2,0,6,-14],[7,3,4,0,null],[11,2,0,10,-22],[11,3,0,0,null],[23,2,0,22,-46],[31,2,0,30,-62]]};
if(JSON.stringify(r)!==JSON.stringify(expected))throw Error(JSON.stringify(r));
```
