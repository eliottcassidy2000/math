# The even-module fourth read first appears mod 512 at ten vertices

For modules of the same size, the first four matched observers determine **every** exterior Hamilton-path count modulo 512. On even sizes only three are needed modulo 256 and below. At modulo 512 the fourth is genuinely new for even sizes, first at **ten vertices**. At that order two modules can even have the same internal Hamilton count over the integers, and agree in every exterior with fewer than six outside vertices modulo 512.

This continues the [mod-64 and mod-128 analysis](https://github.com/eliottcassidy2000/math/blob/26f41b30b46b7b815333c92e55dcde3c2d66c87a/research/tournament-module-mod64-odd-cycle-parity-and-minimal-seven-witness.md) and the [exact matched-observer theorem](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md).

## Four evaluations suffice

For two equal-size module compression polynomials, write F=P−Q. All coefficients of F are even, its exponents have the parity of the common size, and its leading term at that size cancels. The j-th weighted path-cover read can be replaced in order by (j−1)!F(j), by the unit-triangular Stirling change of basis. Mod 512, j≥8 have zero weighted path-cover read. Suppose F(1)=F(2)=2F(3)=6F(4)=0 modulo 512.

Write F(z)=z^ε Σ_i a_i z^(2i), where ε=1 or 2 for odd or even size. From 2F(3)=0, reduce the evaluation at 9 on the inner polynomial modulo 64: 9^i≡1+8i there. Since F(1)=0, Σ_i i a_i≡0 mod 8. Then 25^i≡1+24i mod 64 gives 24F(5)=0 mod 512, and 49^i≡1+16i mod 32 gives 720F(7)=0 mod 512. These use only the three earlier reads.

Write c_l=[z^l]F. For even size, 6F(4)=0 forces c_2≡0 mod 16. F(2)=0 then forces c_4≡0 mod 4 by reduction mod 64; higher even terms are already zero there. Consequently 120F(6)=0 mod 512: the degree-2 weight has 2-adic valuation 5, the degree-4 weight has valuation 7, and higher terms vanish. For odd size, the fourth equality is c_1+16c_3≡0 mod 64. Since c_3 is even, c_1≡0 mod 32. Reducing F(2) modulo 64 then forces c_3≡0 mod 8 (the c_5 term vanishes because c_5 is even). In 120F(6), degree 1 has valuation 4 and degree 3 valuation 6; degree 5 and above vanish with the even coefficients. This kills read six also. Thus the four displayed reads are complete.

For even size the fourth read at 512 is exactly the degree-2 coefficient modulo 16 (the weight is 96), while F(2)=0 already determines this coefficient modulo 8. At mod 256 the fourth read thus vanishes. The same calculations for reads five and six still work at mod 256: F(2) mod 32 forces c_2≡0 mod 8, which kills 120F(6) at that precision, and the argument from F(3) mod 64 still kills read five. The degree-2 coefficient counts odd-cycle packings that contract the module to two atoms, not just spanning cycles.

## Sharp minimum for the even-size fourth bit

If the even size is at most eight, write F(z)=A z^6+B z^4+C z², setting absent coefficients to zero. Equality of the first three reads yields
```
A+B+C = 0 mod 512,
5A+B = 0 mod 128,   since F(2)−4F(1) = 12(5A+B),
10A+B = 0 mod 32,   since F(3)−9F(1) = 72(10A+B).
```
Thus A is divisible by 32 and C≡4A≡0 mod 16. No smaller even module can carry the fourth bit.

On ten vertices take masks 25002416073467 and 10696131525567 with upper-triangular bits in lexicographic order. Both have 3609 internal Hamilton paths. Their degree-2 compression coefficients are 1010 and 938; these are 2·337+4·84 and 2·355+4·57 from single nine-cycles and disjoint odd-cycle pairs covering the module. Direct Hamilton counts on the first four matched observers, reduced modulo 512, are (25,193,169,273) and (25,193,169,17). The difference is 256, and the exact observer theorem gives the six-outside minimum.

## Replay

The Hamilton recursion below keeps residues mod 512; the cycle recursion lists directed cycles once, rooted at their least vertex.

```js
function make(n,z){
 const A=Array.from({length:n},()=>new Uint8Array(n));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=z&1;A[j][i]=1-(z&1);z=Math.floor(z/2);}return A;
}
function outside(A,r){
 const n=A.length,N=n+2*(r-1),B=Array.from({length:N},(_,i)=>Uint8Array.from({length:N},(_,j)=>i<n&&j<n?A[i][j]:0));
 const dir=(i,j)=>{B[i][j]=1;B[j][i]=0;};
 for(let i=0;i<r-1;i++){
  const o=n+i,a=n+r-1+i;
  for(let v=0;v<n;v++){dir(v,o);dir(a,v);}
  for(let j=0;j<r-1;j++){if(i===j)dir(o,n+r-1+j);else dir(n+r-1+j,o);}
  for(let j=i+1;j<r-1;j++){dir(o,n+j);dir(a,n+r-1+j);}
 }
 return B;
}
function H(A){
 const n=A.length,N=1<<n,D=new Uint32Array(N*n);
 for(let s=1;s<N;s++)for(let v=0;v<n;v++)if(s&(1<<v)){
  const t=s^(1<<v);if(!t)D[s*n+v]=1;
  else for(let u=0;u<n;u++)if((t&(1<<u))&&A[u][v])D[s*n+v]=(D[s*n+v]+D[t*n+u])%512;
 }
 return D.slice((N-1)*n).reduce((a,b)=>a+b,0);
}
function coeff2(A){
 const n=A.length,N=1<<n,L=new Uint32Array(N);
 for(let s=0;s<n;s++){
  function go(v,S,k){
   if(k>=3&&(k&1)&&A[v][s])L[S]++;
   for(let j=s+1;j<n;j++)if(!(S&(1<<j))&&A[v][j])go(j,S|(1<<j),k+1);
  }
  go(s,1<<s,1);
 }
 let a=0,b=0;
 for(let s=1;s<N;s++)if(L[s]){
  const t=N-1-s;if(!(t&(t-1)))a+=L[s];
  if(s&1)b+=L[s]*L[t];
 }
 return [2*a+4*b,a,b];
}
const result=[25002416073467,10696131525567].map(z=>{
 const A=make(10,z);return [coeff2(A),[1,2,3,4].map(r=>H(outside(A,r))%512)];
});
if(JSON.stringify(result)!=="[[[1010,337,84],[25,193,169,273]],[[938,355,57],[25,193,169,17]]]")throw Error("mod512");
```

This concerns tournament-module deformation, not the evolving Rule 30 center or the leading Gilbreath boundary.
