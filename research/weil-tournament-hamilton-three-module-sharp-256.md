# A directed triangle hides its three-module Hamilton interaction modulo 256

Replace the three vertices of a directed triangle by nonempty tournament modules. At vertex i independently choose U_i or V_i, of the same size and with the same number of internal Hamilton paths. Let H(e) be the Hamilton count at the cube corner e, with 1 selecting V_i. Then the genuine three-way interaction
```
I = sum_{e in {0,1}^3} (-1)^(3-|e|) H(e)
```
is always divisible by **256**, and not always by 512. For an arbitrary exterior with three marked vertices the general bound is just 64, and it is sharp. So an oriented triangular gluing hides two additional binary digits of the same interacting modules.

## Visit expansion at several portals

Write F_r(W) for the ordered r-path-cover count of W. Collapse every maximal run within a module to its portal. A fixed skeleton word with r_i appearances of the ith portal contributes a product F_{r_i}(W_i): successive appearances label the nonempty path parts. Thus alternating all three replacements simply substitutes the differences d_i(r)=F_r(V_i)−F_r(U_i) into this product. This argument does not factor the counts of admissible skeleton words; it factors the fillings of one named word.

By the [odd-cycle module signature](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-odd-cycle-compression-complete-signature.md), write P_{V_i}−P_{U_i}=2sum_l b_l z^l. The coefficients are even because the module sizes are equal and the empty cycle collections cancel; every exponent l has the same parity as the common size. Equality of internal Hamilton counts gives sum b_l=0. Hence
```
d_i(r) = 2 r! sum_l b_l S(l,r).
```
As d_i(1)=0, all d_i(r) are divisible by 4, and for r≥4 they are divisible by 16. Put a_i=d_i(2)/4 and b_i'=d_i(3)/4. They have the **same parity**: S(l,2) is odd exactly for l≥2; S(l,3) is odd exactly for odd l≥3. In the fixed even-l class both weighted sums vanish modulo two (one is the coefficient sum, the other zero); in the odd-l class the Stirling residues agree. Every three-portal skeleton thus gives 64|I. To see sharpness for arbitrary exteriors, take three directed-triangle probes joined transitively, with one portal in each. No directed Hamilton path can return to an earlier group, so the counts multiply. The five-vertex pair below changes each probe count by 12, giving v₂(12³)=6.

## The directed-triangle improvement

In the three-portal triangle, every collapsed joint skeleton follows the cyclic order. Modulo 4 after removing the factor 4³, we only need visit counts 2 or 3 at each portal. For all 2 or all 3 there are three possible starts, and for each of the other six binary visit patterns there is exactly one start. Consequently
```
I/64 = (a_1+b_1')(a_2+b_2')(a_3+b_3') + 2(a_1 a_2 a_3 + b_1' b_2' b_3') mod 4.
```
The first product is divisible by 8, and the parenthesized sum is even. This proves the bound. Compare [matched-excursion probe minimality](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md): single-portal distinguishability and genuine multi-portal interaction are different reads. The [mod-eight register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-module-hamilton-mod8-proper-cycle-register.md) gives a pair for which the joint bound is attained.

## Exact attainment and replay

In each portal take U=mask 69 and V=mask 76 on five vertices, lexicographically ordered arc bits. Both have 15 internal paths; their compression difference is 2(z³−z), so d(2)=d(3)=12 and every other d(r)=0. All twelve contributing skeletons have the same weight 12³, giving I=20,736=81·256. Direct 15-vertex path DP verifies the four count levels (by number of V modules): 178,036,299; 182,813,895; 187,866,675; 193,215,375.

```js
function board(z){
 const A=Array.from({length:5},()=>Array(5).fill(0));
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
  A[i][j]=z&1; A[j][i]=1-(z&1); z>>=1;
 }
 return A;
}
const B=[board(69),board(76)];
function corner(e){
 return Array.from({length:15},(_,i)=>Array.from({length:15},(_,j)=>{
  const a=Math.floor(i/5),b=Math.floor(j/5);
  return a===b ? B[(e>>a)&1][i%5][j%5] : Number((a+1)%3===b);
 }));
}
function ham(A){
 const n=A.length, M=1<<n, D=new Float64Array(n*M);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let b=s;b;b&=b-1){
  const j=31-Math.clz32(b&-b), w=D[s*n+j];
  if(!w)continue;
  for(let t=(M-1)^s;t;t&=t-1){
   const x=t&-t,k=31-Math.clz32(x);
   if(A[j][k])D[(s|x)*n+k]+=w;
  }
 }
 return D.slice((M-1)*n).reduce((a,b)=>a+b,0);
}
const h=Array.from({length:8},(_,e)=>ham(corner(e)));
if(h[7]-h[6]-h[5]-h[3]+h[4]+h[2]+h[1]-h[0]!==20736)
 throw Error("three-way sharpness");
```

These are exact modular cancellation results for tournament substitutions. They do not give a distribution theorem for the Hamilton counts or change any Rule 30 time row.
