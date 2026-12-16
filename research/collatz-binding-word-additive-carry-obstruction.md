# Two table moduli block additive realization at the binding grid radius

**Finite exact.** In the [original T=1373 table-square certificate](https://github.com/eliottcassidy2000/math/blob/8f02acc6fcb0da04f818b62f864fcdfbc9c4fab4/research/collatz-fresh-xor-same-exact-grid-radius.md), the binding product is R=287593994427270674814, and its literal twenty-bit floor-parity word is 76234. Existing XOR triangle words are realized by separate physical products. This note asks a stricter question: can the binding product be written as R=P+Q with both summands in the existing positive grid windows and their words XORing to its word?

**No, even before factorability.** The eighth and ninth table moduli alone force the smaller summand to lie in [1,693]; no single table modulus excludes all integer pairs satisfying the original radius. With all twenty tables the least *integer-relaxed* radius of such a split is exactly N−693=151146495560251928, attained by P=693, Q=R−693. The original radius is only 37786623890062949. This does not assert that Q factors in the allowed square, nor that a nonadditive physical XOR triangle containing the binding word is impossible.

## Carry criterion

For each modulus m write w_m(x)=floor(x/m) mod 2. If P+Q=R, then w_m(P) xor w_m(Q) xor w_m(R) is the carry from (P mod m)+(Q mod m). Thus the XOR identity is equivalent to P mod m <= R mod m simultaneously for the selected moduli. Use symmetry to take 1 <= P <= floor(R/2). One modulus cuts this range into closed intervals [km,km+R mod m]. The sorted interval intersection, not the separate residue spectra, retains the common integer lift. This is the [bounded integer-lift atlas mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md).

For the eighth and ninth moduli the remainders of R are respectively 693 and 819. Their intervals intersect in exactly [1,693] on the relevant half-line. All other residues accept that interval too (its points are below all moduli and none of their remainders is smaller than 693). The closest positive grid multiple to any such P is N. At P=693, the other summand lies exactly D+693 below the grid point 1903N, where D is the original radius, so the bottleneck is N−693. Testing each single modulus against both original grid windows proves the sharp two-modulus diagnostic in the factorization-relaxed model.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const M=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);M.push(...M.map(x=>x+12n));
const R=287593994427270674814n,D=N/4n-206n;
const min=(x,y)=>x<y?x:y,max=(x,y)=>x>y?x:y;
function clip(I,J){
 let i=0,j=0,C=[];
 while(i<I.length&&j<J.length){
  const [a,b]=I[i],[c,d]=J[j],x=max(a,c),y=min(b,d);
  if(x<=y)C.push([x,y]);
  if(b<d)i++;else j++;
 }return C;
}
let S=[[1n,R/2n]],counts=[];
for(const m of M){
 const H=[];
 for(let x=0n;x<=R/2n;x+=m)H.push([x,x+R%m]);
 S=clip(S,H);counts.push(S.length);
}
let G=[],F=[];
for(let k=1n;k<=1927n;k++){
 G.push([k*N-D,k*N+D]);
 F.unshift([R-k*N-D,R-k*N+D]);
}
const A=clip(clip(S,G),F);

function menu(J) {
 let S=[[1n,R/2n]];
 for(const i of J){
  const H=[],m=M[i];
  for(let x=0n;x<=R/2n;x+=m)H.push([x,x+R%m]);
  S=clip(S,H);
 }
 return S;
}
const I=menu([7,8]);
if(I.length!==1||I[0][0]!==1n||I[0][1]!==693n||A.length)
 throw Error("interval certificate");
for(let i=0;i<M.length;i++)
 if(!clip(clip(menu([i]),G),F).length)throw Error("one modulus suffices");
const word=P=>M.reduce((w,m,i)=>w|(Number(P/m&1n)<<i),0);
if((word(693n)^word(R-693n))!==word(R)||word(R)!==76234)throw Error("word");
if(R>1903n*N||1903n*N-R!==D||D+693n>N-693n)throw Error("radius");
```

The obstruction is specifically integer addition at a fixed target. It supplies a local distinction between literal arithmetic and pooled GF(2) closure; it is not a Collatz descent result.
