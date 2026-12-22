# Critical quartic-character phase rigidity at p=41 by two marked evaluations

2026-12-22. **Finite-exact theorem:** for p=29,37,41, every nonconstant polynomial F:F_p -> {1,-1,i,-i} of degree <=(p-1)/2 is a fourth-root multiple of an irreducible monic quadratic raised to (p-1)/4. Normalized F(0)=1 counts are 407,667,821. The p=29,37 counts independently agree with the contemporaneous [asymmetry audit](https://github.com/eliottcassidy2000/abstract-structures/blob/d8a75a131eb95bd279d9323e6ef64fb43feb6213/frontier/quartic-character-critical-degree-29-37-asymmetry-audit.md); p=41 is the additional result. No general classification or p=101 exhaustiveness is claimed.

## 1. Affine normalization reduces the exhaustive problem by another bit pair

For p≡1 mod4 set d=(p-1)/2 and choose i^2=-1. A nonconstant F with only two values would give a nonconstant 0/1 polynomial of degree <=d<p-1. Its sum over the field would vanish modulo p by the power sums; its actual number of ones lies in 1,...,p-1, contradiction. Thus F takes at least three fourth roots. Two have ratio i (choose the order appropriately). Choose x0,x1 with that ratio and transform x -> x0+(x1-x0)x and divide by F(x0). This preserves degree and alphabet and gives
F(0)=1, F(1)=i.
The family of normalized powers of irreducible quadratics is invariant under this operation and its inverse (affine substitution preserves irreducibility, monic rescaling only multiplies by a root of unity). So it is enough to exhaust this *two-mark slice*. No assumption about reflection or leading coefficient is needed.

The pinned quadratic family has exactly (p^2-1)/8 elements. Indeed for monic Q=X²+bX+c, put r=Q(1)/Q(0). Condition r^((p-1)/4)=i selects (p-1)/4 nonsquare r. For each, b=(r-1)c-1. The discriminant as function of c is (r-1)^2 c²-2(r+1)c+1. It has nonzero discriminant 16r, so no roots in F_p; its Legendre sum is -1 because its leading coefficient is a square. Thus exactly (p+1)/2 values of c make that polynomial nonsquare, all nonzero; they give distinct monic irreducible quadratics. The normalized powers are distinct since their two roots with multiplicities uniquely recover Q. This proves the predicted pinned count without enumerating the quadratics.

## 2. Four-probe syndrome join

Fix the d+1 values at x=0,...,d; they determine the polynomial. Split the remaining d-1 unpinned values into a=floor((d-1)/2) and b=d-1-a positions. Precompute the Lagrange evaluation rows for the remaining d field points. Each row is the sum of the two half contributions plus the two fixed terms. Store all second-half projections on the first FOUR extra points in a base-p keyed table (including all collisions). For each first-half assignment and each of the 4^4 possible desired output quadruples, retrieve every compatible second half. Check all later evaluation points. Every candidate occurs exactly once: its two half words and four probe outputs are uniquely determined. All arithmetic is integer mod p; there are no randomized filters.

|p|d|i|half sizes|four-probe joined candidates|passing|predicted|outside family|
|---:|---:|---:|---|---:|---:|---:|---:|
|29|14|12|4^6,4^7|24,617|105|105|0|
|37|18|6|4^8,4^9|2,347,335|171|171|0|
|41|20|9|4^9,4^10|24,904,538|210|210|0|

This proves the new p41 full classification: 820 nonconstant normalized polynomials plus the constant. Without affine normalization our independent check got 407 at 29 (98,468 survivors immediately after the join) and 667 at 37 (9,391,507 joined candidates). In each case every final function was individually compared with the quadratic family.

## 3. Exact JavaScript replay

```js
function modpow(a,n,p){let x=1;while(n){if(n&1)x=x*a%p;a=a*a%p;n>>=1}return x}
function count(p){
 let d=(p-1)/2,root=Array.from({length:p},(_,i)=>i).find(i=>i*i%p===p-1),vals=[1,root,p-1,p-root],a=Math.floor((d-1)/2),b=d-1-a,k=4,evals=[];
 for(let x=d+1;x<p;x++){let row=[];for(let j=0;j<=d;j++){let u=1,v=1;for(let t=0;t<=d;t++)if(t!==j){u=u*(x-t+p)%p;v=v*(j-t+p)%p}row.push(u*modpow(v,p-2,p)%p)}evals.push(row)}
 let n1=4**a,n2=4**b,table=new Int32Array(p**k),link=new Int32Array(n2),A=new Uint8Array(d*n1),B=new Uint8Array(d*n2);table.fill(-1);
 let okVal=new Uint8Array(p);for(let v of vals)okVal[v]=1;
 function project(N,n,offset,matrix,constant){
  for(let w=0;w<N;w++){let o=w*d;for(let t=0;t<d;t++){let s=constant?evals[t][0]+root*evals[t][1]:0;for(let i=0;i<n;i++)s+=vals[(w>>(2*i))&3]*evals[t][offset+i];matrix[o+t]=s%p}}
 }
 project(n1,a,2,A,true);project(n2,b,2+a,B,false);
 for(let w=0;w<n2;w++){let key=0;for(let t=k-1;t>=0;t--)key=key*p+B[w*d+t];link[w]=table[key];table[key]=w}
 let cts=0,tested=0,nonquad=0,families=new Set();
 for(let b0=0;b0<p;b0++)for(let c0=0;c0<p;c0++){
  let discr=(b0*b0-4*c0+4*p*p)%p;if(discr===0||modpow(discr,(p-1)/2,p)!==p-1)continue;
  let s=modpow(modpow(c0,(p-1)/4,p),p-2,p),word=Array.from({length:d+1},(_,j)=>modpow((j*j+b0*j+c0)%p,(p-1)/4,p)*s%p);if(word[1]===root)families.add(word.join(","))
 }
 let targets=new Uint8Array(4**k*k);for(let i=0;i<4**k;i++)for(let j=0;j<k;j++)targets[i*k+j]=vals[(i>>(2*j))&3];
 for(let u=0;u<n1;u++){
  let o=u*d,base0=A[o],base1=A[o+1],base2=A[o+2],base3=A[o+3];
  for(let t=0;t<targets.length;t+=k){
   let v0=targets[t]-base0;v0+=v0<0?p:0;let v1=targets[t+1]-base1;v1+=v1<0?p:0;let v2=targets[t+2]-base2;v2+=v2<0?p:0;let v3=targets[t+3]-base3;v3+=v3<0?p:0;
   let key=v0+p*(v1+p*(v2+p*v3));
   for(let w=table[key];w>=0;w=link[w]){
    tested++;let oo=w*d,j=k;for(;j<d;j++){let s=A[o+j]+B[oo+j];if(s>=p)s-=p;if(!okVal[s])break}if(j<d)continue;
    cts++;let word=[1,root];for(let i=0;i<a;i++)word.push(vals[(u>>(2*i))&3]);for(let i=0;i<b;i++)word.push(vals[(w>>(2*i))&3]);if(!families.has(word.join(",")))nonquad++;
   }
  }
 }
 return {p,d,root,cts,tested,families:families.size,nonquad};
}
for(let p of [29,37,41]){
 let z=count(p); console.log(z); if(z.nonquad||z.cts!==(p*p-1)/8)throw Error("counterexample");
}
```

## 4. Three older structural routes

- [Nonsplit torus excluding repeated irreducible quadratic Paley quartics](https://github.com/eliottcassidy2000/math/commit/743d67ad4bd6d9826e7a96c5eb3ec808b0dcacb6): transitivity on conjugate pairs trades raw polynomial lifting for a marked field chart. Here it motivates preserving a pair of input evaluations rather than assuming a reflection axis.
- [Quartic Jacobian normalization and affine V4 geometry](https://github.com/eliottcassidy2000/math/commit/cf80b9ea5a38d58d031d0bf2acbca17cf4d4b055): separate quartic resolvent symmetry from coordinate normalization; our 1,i pin is a named operation on the actual quartet.
- [Lonely Runner anchored-tail affine normalization](https://github.com/eliottcassidy2000/math/commit/79abf38f69b135ed3cbd2658f0629b464715968f): the point of normalization is avoiding redundant copies before testing the exceptional configurations, not assuming the arithmetic progression itself.

The [square-Wronskian criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797983393110169) remains the conceptual all-prime target; this exact pinned census excludes additional asymmetric configurations at a larger prime, but it does not prove the critical p101 classification or the Fermat-prime cutoff.
