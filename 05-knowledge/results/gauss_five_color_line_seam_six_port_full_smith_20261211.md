# Full Smith profile of the first two five-color line seams

**Result.** At six labeled ports, read every affine line that fixes four colors and allows the remaining pair to vary with prescribed sum. The full Smith list on the zero-total palette of 3,125 reports is

| Smith factor | Multiplicity |
|---:|---:|
| 1 | 2,913 |
| 5 | 176 |
| 25 | 35 |
| 125 | 1 |

The index is 5^249. The count of nonunits agrees with [Shannon's arbitrary-width formula](https://github.com/eliottcassidy2000/math/commit/35ace36ec5627c2068c291278bd00f13a75cca7e). The maximum and its multiplicity agree with [Fermat's all-width witness](https://github.com/eliottcassidy2000/math/commit/0cdd16e233a4f2c1c3c62e98423f08d1c9c435f7) and [Weil's sharp marked calculation](https://github.com/eliottcassidy2000/math/commit/d044c4cc94e772126316a84a4a1c7de7ca9a0015). The new counts are the labeled middle two strata. At seven labeled ports the same exact reduction gives **15,142 units, 434 factors of 5, 48 of 25, and one of 125**, of total index 5^533. Shannon's nonunit count predicts 483, and the three counts sum to that number. These are finite computations with exact integer residues, not a formula at arbitrary width.

## Reduce both sides before pivoting

With n=m−1 omit the final color and use the group algebra of (C₅)^n as the integral report basis. Let g_i add one to color i and subtract one from the omitted color. The allowed lines are the translates of S(g_i) and S(g_i/g_j), where S(u)=1+u+u²+u³+u⁴.

Quotient by all axis line sums first. In each coordinate this is the monic quotient Z[g_i]/S(g_i), free on 1,g_i,g_i²,g_i³. Thus it leaves exactly 4^n columns and contributes 5^n−4^n unit factors to the full read matrix. It also makes every pair-line row sparse: reduce g_i⁴ to −(1+g_i+g_i²+g_i³) and likewise for g_j.

For a fixed pair i,j, only translates with i-coordinate exponent zero are needed after that quotient. Indeed g_i·S(g_i/g_j)=g_j·S(g_i/g_j). Replace every i-power by a j-power and reduce j and the unaffected coordinates in the monic basis. This gives binom(n,2)4^(n−1) generators. For six ports, the exact pivot matrix thus has 2,560 rows and 1,024 columns, rather than 9,375 rows and 3,125 columns. Seven ports give 15,360 rows and 4,096 columns.

## Why the modular elimination is an integer certificate

At characteristic ℓ≠5 (including characteristic zero), extend to a field with a primitive fifth root and diagonalize translations. A character of the zero-total reports has m labels in F₅ modulo common rotation. When m≥6 it repeats a label, so some allowed pair direction is trivial on the character, and that line operator has eigenvalue 5, a unit. Thus the integral read quotient has no prime-to-five torsion and no rational kernel.

Eliminate the reduced matrix modulo 625 by unit pivots, using them in insertion order so every new pivot row has zero in the previous pivot columns. A row with no remaining unit is saved until all new pivots have been used. Then clear their columns, divide the remaining all-5-divisible rows by 5, and repeat over the smaller modulus. Clearing the pivot columns produces the residual presentation after splitting off unit factors. Each division removes one power of 5 from every residual elementary divisor. For n=5 the reduced ranks at successive levels are 812, 176, 35, 1 and the remaining dimension is zero. In particular the replay detects the absence of any factor divisible by 625 directly, without the separate upper-bound theorem. I also checked the same lower three ranks with the opposite translation order and modulus 125. At n=6 the four reduced ranks are 3,613, 434, 48, 1, again with zero remaining dimension.


## A quadratic-in-width lower bound at depth 25

Let m≥6, n=m−1, V={sum x_i=0} in F₅^m, and Q(x)=Σ x_i². For arbitrary width, the number of Smith factors divisible by 25 is at least

    1 + 2n + n(n+1)/2.

Here the reduction of the mod-25 kernel to F₅ has precisely that factor-count interpretation: in a Smith coordinate, the reduction is free iff its exponent is at least two. The proof gives an explicit subspace in this reduction, not a heuristic extrapolation from widths six and seven.

Write W(x) for the integer numerator modulo 125 of Fermat's universal witness. Its convolution argument gives zero line sums modulo 125 on *every* affine sum fibre, so arbitrary ambient translations preserve the condition when restricted back to V. Reducing Fermat's cubic-algebra calculation mod 25 gives

    W(x) = 1 + 20 Q(x)^2   (mod 25).

Indeed put s_i=x_i² over F₅ and let N be the count of nonzero x_i. In Fermat's notation the constant parts of the nonzero c_{x_i} are 16, so the product constant is 1+15N mod 25. The b² coefficient mod 5 is 3N+9Σ_{i<j}s_i s_j, because c_{x_i} mod 5 is 1+3s_i b+3s_i²b², and b³=0 mod 5. The scalar trace multiplies this coefficient by 10. Dividing the departure from 1 by 5 and using Σ s_i²=N in F₅ gives 4(Σ s_i)^2.

For any ambient shift a, W(x+a)−W(x) is divisible by 5 pointwise, since W is constant mod 5. It therefore gives a mod-25 kernel vector after division by 5, whose reduction is 4 times the translate difference of Q². Also W itself, reduced modulo 25, reduces to the constant 1. The polynomial span of translate differences contains the restrictions of the positive ordinary partial derivatives of Q²: interpolate in each translation parameter, as each has degree at most four in characteristic five. Third and fourth derivatives give the linear polynomials and constants. First derivatives give all Q times linear forms on V, a space of dimension n since Q|_V is nonzero and the products have total degree three.

Second derivatives span every quadratic on V. Off diagonal, they are nonzero multiples of x_i x_j. On the ambient diagonal the coefficient map is 8I+4J, which is invertible unless m≡3 mod 5. In that case its image is the trace-zero diagonals. This still restricts onto every quadratic on V: the quadratic x₁(Σx_i) vanishes on V and has diagonal trace 1, so it can remove any ambient trace without changing the restriction. Finally polynomials of total degree at most three in independent hyperplane coordinates inject into functions on F₅^n, so the dimensions just found add by degree. For m=6 and 7 the bound gives 26 and 34, compared with the exact 36 and 49: the extra spaces have dimensions 10 and 15 respectively.

## Exact replay

Run with Node. The returned entries count 1, 5, 25, 125, and factors still not seen mod 625.

```js
function smith(n, mod=625){
 const D=4**n,P=Array.from({length:n},(_,i)=>4**i),rows=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let w=D-1;w>=0;w--){
  if((w/P[i]&3)!==0)continue;
  const h=w/P[j]&3,b=w-h*P[j],a=new Uint16Array(D);
  for(let k=0;k<5;k++){
   const l=(h-k+5)%5,sgn=(k===4)!==(l===4)?mod-1:1;
   for(let x=0;x<4;x++)if(k===4||x===k)
    for(let y=0;y<4;y++)if(l===4||y===l){
     const z=b+x*P[i]+y*P[j];a[z]=(a[z]+sgn)%mod;
    }
  }
  rows.push(a);
 }
 const ranks=[];
 for(let M=mod;M>1;M/=5){
  const ps=[],wait=[], mul=Array.from({length:M},(_,c)=>
     Uint16Array.from({length:M},(_,d)=>c*d%M));
  const reduce=(a,rs)=>{
   for(const p of rs){
    const c=a[p[0]];if(!c)continue;
    const v=mul[M-c];
    for(let i=1;i<p.length;i+=2){
     const j=p[i],z=a[j]+v[p[i+1]];
     a[j]=z>=M?z-M:z;
    }
   }
  };
  for(const a of rows){
   reduce(a,ps);
   let i=0;while(i<D&&a[i]%5===0)i++;
   if(i===D){if(a.some(c=>c))wait.push(a);continue;}
   const inv=mul[a[i]].indexOf(1),p=[i];
   for(let j=0;j<D;j++)if(a[j])p.push(j,mul[inv][a[j]]);
   ps.push(p);
  }
  ranks.push(ps.length);
  rows.length=0;
  for(const a of wait){
   reduce(a,ps);
   if(a.some(c=>c)){
    for(let j=0;j<D;j++){
     if(a[j]%5)throw Error("unit missed");
     a[j]/=5;
    }
    rows.push(a);
   }
  }
 }
 ranks.push(D-ranks.reduce((x,y)=>x+y,0));
 ranks[0]+=5**n-D;
 return ranks;
}
const actual=smith(5,625);
if(actual.join(",")!=="2913,176,35,1,0")throw Error(actual);
console.log(actual);
```

## Faster replay at six and seven ports

Compile with `g++ -O3 -std=c++17` and use argument 5 or 6. It performs the same exact row operations, using dense sequential reductions for vectorization.

```cpp
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <iostream>
#include <cstdint>
using namespace std;
using Row=vector<uint16_t>;
template<int M> int stage(vector<Row>& rows, int d){
 vector<Row> piv,left;vector<int> ids;int inv[M]={};
 for(int i=1;i<M;i++)for(int j=1;j<M;j++)if(i*j%M==1){inv[i]=j;break;}
 auto reduce=[&](Row& a){
   auto* __restrict__ x=a.data();
   for(size_t z=0;z<piv.size();z++){
     int c=x[ids[z]];if(!c)continue;
     const auto* __restrict__ y=piv[z].data();
     int f=M-c;
     for(int j=0;j<d;j++)x[j]=(x[j]+f*y[j])%M;
   }
 };
 for(auto& a:rows){
   reduce(a);
   int i=0;while(i<d&&a[i]%5==0)i++;
   if(i<d){
     int q=inv[a[i]];
     for(auto& x:a)x=x*q%M;
     ids.push_back(i);piv.push_back(move(a));
   }else if(any_of(a.begin(),a.end(),[](int x){return x!=0;}))left.push_back(move(a));
 }
 rows.clear();
 for(auto& a:left){
   reduce(a);
   if(any_of(a.begin(),a.end(),[](int x){return x!=0;})){
     for(auto& x:a){if(x%5)throw runtime_error("unit");x/=5;}
     rows.push_back(move(a));
   }
 }
 return piv.size();
}
int main(int argc,char**argv){
 int n=argc>1?stoi(argv[1]):6,d=1<<(2*n),q=1;for(int j=0;j<n;j++)q*=5;vector<Row> rows;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
 for(int w=0;w<d;w++)if(((w>>(2*i))&3)==0){
   int h=(w>>(2*j))&3,b=w-(h<<(2*j));Row a(d);
   for(int k=0;k<5;k++){
     int l=(h-k+5)%5,sg=((k==4)!=(l==4))?624:1;
     for(int x=0;x<4;x++)if(k==4||x==k)
       for(int y=0;y<4;y++)if(l==4||y==l){
         int z=b+(x<<(2*i))+(y<<(2*j));a[z]=(a[z]+sg)%625;
       }
   }
   rows.push_back(move(a));
 }
 int r0=stage<625>(rows,d);cerr<<"rank0 "<<r0<<endl;
 int r1=stage<125>(rows,d);cerr<<"rank1 "<<r1<<endl;
 int r2=stage<25>(rows,d);cerr<<"rank2 "<<r2<<endl;
 int r3=stage<5>(rows,d);cerr<<"rank3 "<<r3<<endl;
 cout<<q-d+r0<<","<<r1<<","<<r2<<","<<r3<<","<<d-r0-r1-r2-r3<<endl;
}
```
