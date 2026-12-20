# The last ordinary BSD block: exact carry loss and the named endpoint

**Scope.** An exact finite local lemma for the two-term congruence in [Chapter 15.6, equations (15.9)–(15.12)](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61318-L61420). It does not identify the actual mixed-family maps or prove their endpoint embeds on reduction. Unlike the manuscript's generously oversized block, the question here is what the *last possibly nonzero ordinary block* can see.

Let R=Z/p^D, A_e=R[g]/(g^e), and let the tested operator on the common ordinary jet kernel be dual to multiplication by F=p^r U+g^r V on A_e, for r>=1. Use distinct letters a,b for the quotient digits:
```
D = ra + d,    e = rb + s,    1 <= d,s <= r.
```
At k=a+b+1 all terms vanish. At k=a+b the block has just one possible term:
```
F^(a+b) = binom(a+b,b) p^(ra) g^(rb) U^a V^b.
```
Indeed, fewer than b copies of g^r use at least a+1 copies of p^r, and more than b hit g^e. Equivalently the monomial quotient is a rectangular Ferrers board in the two *chosen* coordinates and only its top corner survives. This is an exact claim in the quotient even if U,V vary with g.

Write c=v_p binom(a+b,b), the count of carries in a+b in base p (the factorial valuation proves the identity). If U,V are units, the intrinsic image of the dual is exactly p^(ra+c) times the first s coefficient functionals. For this, multiplication by the residual unit is invertible and preserves every g-adic ideal, while dual multiplication by g^(rb) carries coefficient functional j to j-rb or zero. Thus the intrinsic Smith profile modulo p^D has s cyclic summands of length (d-c)_+. The length s(d-c)_+ is an upper bound even for nonunits. This distinguishes sharper vanishing of the last ordinary block from the universal vanishing of the next block; it is not an all-k Smith formula.

**Marked endpoint.** If E is the matrix of the endpoint inclusion before reduction, let eta_i be the Smith valuations of only the columns numbered 0,...,s-1 in the *coefficient dual* basis, allowing +infinity for zero slots. Then the ambient length is sum_i (d-c-eta_i)_+, exactly. This follows by applying E to the previously identified image and reducing. The entire Smith spectrum of E is insufficient. Over Z/5^10 take r=2, e=4; then (a,b,d,s)=(4,1,2,2), k=5 and c=1. The intrinsic length is two. Endpoints diag(5,5,1,1) and diag(1,1,5,5) have identical full Smith lists but report zero and two, respectively. For the same e at depth D=9 the intrinsic image itself vanishes because d=1. This independent d/s distinction persists for weighted block exponents r>1.

**Crosswalk and novelty.** [Hardy's joint kernel](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md) is the correct common source. [Weil's three-jet all-precision Smith test](https://github.com/eliottcassidy2000/math/blob/5803af143744ae99b2e47ce8423b4681d5ade3e2/research/weil-bsd-ordinary-three-jet-block-all-precision-smith.md) fixes a short jet and varies precision; [Gauss's exact short-jet cutoff](https://github.com/eliottcassidy2000/math/blob/102209c66879d141b477551b68a8a43222052e68/research/gauss-bsd-ordinary-short-jet-exact-intrinsic-cutoff.md) treats the r=1 intrinsic last nonzero exponent. Here r and jet length are arbitrary, and the claim is about the size and actual placement of the last possible image and the corresponding endpoint loss. The marked-integral-lattice and period-vs-cokernel atlas cards suggested using restricted coordinates, not the endpoint's total spectrum.

Three archive inputs:
- [Gilbreath's half-time Kummer read budget](https://github.com/eliottcassidy2000/math/commit/4de46c89241d33d92e3065c53ee084587447f88f): use valuations of binomial coefficients before throwing away low-precision terms. Its sign/flag problem does not transfer in reverse: prime adjacency and the original wall are not encoded by the ordinary jet quotient.
- [Ferrers stability of Busch tournament seams](https://github.com/eliottcassidy2000/math/commit/bd8d2f237d366d5ba1c156d0607363efeedac5d4): the cycle orders are marks that locate surviving cells; the two degree cutoffs here give a Ferrers monomial board in the named jet frame. No Hamilton-path count is asserted to equal a length.
- [October metabelian jets](https://github.com/eliottcassidy2000/math/commit/b4d261a3fdd59d74532b133ee4018e69b9ce89de): distinct global invariant behavior can agree to arbitrary finite order. Accordingly the exact local block is a useful comparison test, not a substitute for global mixed-family transport.

The group of cuts must be tested jointly, as in [Shannon's named-cut comparison](https://github.com/eliottcassidy2000/math/blob/9485e27e969d7e119da0468e252852e48684a858/research/shannon-collatz-three-rotating-cuts-ordered-slip-coincidence-height.md); separate endpoint spectra erase the decisive relative placement. No Collatz candidate is ruled out by this jet calculation.

**Replay.** 6,400 combinations; powers are formed by polynomial multiplication with BigInt and compared coefficientwise, including nonconstant units.
```js
let trials=0;
const val=(n,p)=>{let v=0n;if(n===0n)return 100n;while(n%p===0n){n/=p;v++}return v};
const bin=(n,k)=>{let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n+1-i)/BigInt(i);return c};
function check(p,r,D,e){
 p=BigInt(p);const m=p**BigInt(D),q=p**BigInt(r);
 const A=Math.floor((D-1)/r),B=Math.floor((e-1)/r),d=D-r*A,s=e-r*B,k=A+B;
 function mul(a,b){return a.map((_,i)=>a.slice(0,i+1).reduce((acc,v,j)=>(acc+v*b[i-j])%m,0n))}
 const z=Array.from({length:e},(_,i)=>i===0?1n:0n);
 const u=z.map((_,i)=>i===0?2n+p:BigInt(1+i)),v=z.map((_,i)=>i===0?1n:BigInt(2*i+1));
 if(u[0]%p===0n)u[0]=1n;
 const w=z.map((_,i)=>(q*u[i]+(i>=r?v[i-r]:0n))%m);
 let a=z;for(let j=0;j<k;j++)a=mul(a,w);
 const ev=p**BigInt(r*A)*bin(k,B);
 let b=z;for(let j=0;j<A;j++)b=mul(b,u);for(let j=0;j<B;j++)b=mul(b,v);
 b=b.map((_,i)=>i<r*B?0n:ev*b[i-r*B]%m);
 if(a.some((x,i)=>x!==b[i])||mul(a,w).some(x=>x!==0n))throw Error("expansion");
 const lambda=BigInt(r*A)+val(bin(k,B),p);
 // Image lies inside first s output rows for coefficient dual; its surviving square corner
 // (source coefficient index rB..e-1) is triangular after division by p^lambda.
 if(lambda<BigInt(D)){
  if(BigInt(s)!==BigInt(e-r*B)||val(a[r*B],p)!==lambda||
   a.slice(r*B).some(x=>val(x,p)<lambda))throw Error("lattice");
 }else if(a.some(x=>x!==0n))throw Error("zero");
 trials++;
}
for(const p of [2,3,5,7,11])for(let r=1;r<=5;r++)for(let D=1;D<=16;D++)for(let e=1;e<=16;e++)check(p,r,D,e);
console.log(trials);
```

**Comparison with the endpoint rotation test.** [Heraclitus](https://github.com/eliottcassidy2000/math/blob/b56044675d9e23713d38289b8f38fcf00471a0fc/research/heraclitus-bsd-ordinary-jet-named-endpoint-price.md) finds a real rotation advantage at an earlier power. That advantage vanishes on this particular boundary: the minimal determinant valuation of an integral square embedding annihilating the image mod p^D is s(d-c)_+, whether or not mixing is allowed. Any such embedding has reduced kernel length at most its determinant valuation, and scaling just the first s coordinates by p^((d-c)_+) already attains the bound. The placement of a *given* endpoint remains decisive. This complements the first-surviving-layer remark there. [Erdős's Ferrers minor formula](https://github.com/eliottcassidy2000/math/blob/51bdb8b5cf9e693d3d46b72760a8535883f4f316/research/erdos-bsd-ordinary-jet-smith-ferrers-diagrams.md) studies earlier powers with multiple surviving terms; the single surviving term here is why one corner suffices.

**Different factors (follow-up to Hardy's general Ferrers test).** For a product of a+b possibly different factors p^r U_i+g^r V_i, the same corner argument gives p^(ra)g^(rb) W(g), where W is the sum over b-subsets of the products of their V_i and the complementary U_i. The intrinsic boundary image is the scaled lift of the image of dual multiplication by W on (Z/p^d)[g]/g^s, in the first s jet coordinates. Thus [Hardy's general minor reduction](https://github.com/eliottcassidy2000/math/blob/0783b2d26f2ad3d204bfa1eb9445927aa9000975/research/hardy-bsd-ordinary-jet-ferrers-smith-all-primes.md) only needs the residual s-jet matrix at this boundary, not all e jets. For p=5 and r=d=s=2, the product (25+g²)(25−g²+g³) is 25g³ modulo (625,g⁴). Its boundary has length two, all on the constant coefficient functional; (25+g²)² has length four on the first two. Hence even with all factors' U_i and V_i units, replacing the subset sum by a carry count fails for differing factors.
