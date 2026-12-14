# The Pascal simplex seam has a closed integral Smith formula

The [circular Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/a3bbcc0bd110759bea566d158aab78baa4782dce/abstract-concepts/circular-pascal-staircase-boundary-smith-compression.md) compresses to a geometric contact matrix, and the [inner order-eight band](https://github.com/eliottcassidy2000/math/blob/20761b8c69d24b55542759eee76adffbfe5f7f4b/research/gilbreath_pascal_inner_order_eight_band_all_scale_exclusion_20261214.md) can miss every integer radius. The straight simplex cut has a different behavior: powers of **every** prime eventually occur at literal integer cuts, and their multiplicities have a closed formula.

Let M=2^m and S=M−1. The padded binary matrix A_r on 0≤i,j<M is 1 iff i&j=0 and i+j≤S−r, where 0≤r≤S. Put r=2^a with 0≤a<m and v=m−a. Then its integer cokernel is
```
Z^(2^a binom(v,floor(v/2)))  ⊕  ⨁_(j=2)^ceil(v/2) (Z/j)^(2^a b_v(j)),
b_v(j) = binom(v,floor(v/2)−j) + binom(v,ceil(v/2)−j).
```
A binomial with negative lower index is zero. This is a cyclic decomposition, not an assertion that the displayed j's are arranged as Smith invariant factors. For each prime independently, sort valuations and align the valuation lists to recover invariant factors. The first p^e primary factor occurs at v=2p^e−1. The full square r=0 is unimodular.

## A row reflection makes the seam multiplication in a Boolean ring

Use R=Z[x_0,…,x_(m−1)]/(x_0²,…,x_(m−1)²), with monomials indexed by bit masks. Reflect rows by u=S XOR i. A nonzero entry of the reflected board has j⊆u. Its omitted-bit mask d=u XOR j then satisfies the **integer** equality i+j=S−d, because all relevant supports are disjoint. Thus the reflected matrix is multiplication by
```
F_r = Σ_(d≥r) x^d
```
for every integer r in range. At r=0 this is the unit ∏(1+x_b). At r=2^a the sum factors as
```
(∏_(b<a)(1+x_b)) · (∏_(b≥a)(1+x_b) − 1).
```
Cancel the first unit by an integral unimodular operation. Each low-bit monomial gives one copy of the high-bit operator. On the high-bit ring make the integral triangular change of generators
```
y_b = x_b ∏_(a≤c<b)(1+x_c).
```
It preserves y_b²=0 and is invertible by solving successively for each x_b (each old factor is a unit). Telescoping gives Σy_b=∏(1+x_b)−1. Therefore the high-bit operator is integrally conjugate to multiplication by Σx_b. This is the adjacent-rank upward incidence operator of the Boolean lattice, not a logarithm requiring division by factorials.

## Incidence diagonal and multiplicities

The map from degree t to degree t+1 is the adjacent subset inclusion matrix. For t≤(v−1)/2, [Wilson's integral diagonal form](https://www.sciencedirect.com/science/article/pii/S0195669813800467) gives entries t+1−i, 0≤i≤t, with multiplicity binom(v,i)−binom(v,i−1). Above the center use transpose and complementation to reflect to t'=v−1−t. Row and column blocks for distinct degrees are disjoint, so their integral diagonal presentations can be concatenated. For fixed j, sum these differences with i=t+1−j. When v is even, all levels are paired; when v is odd, the central one occurs just once. Telescoping gives b_v(j). The maximum nonunit base order is ceil(v/2), so the first p^e factor is exactly at the stated v. Each rectangular block has full possible rational rank, and summing adjacent block ranks leaves free rank binom(v,floor(v/2)) per high-bit copy.

For example m=5, a=0 has (Z/2)^6 ⊕ Z/3 as torsion, i.e. five 2's and a 6 in Smith order. On the m=7 board the a=0 cut has torsion (Z/2)^28 ⊕ (Z/3)^8 ⊕ Z/4. The next dyadic strips give repeated copies of smaller boards, not a different circular Pell condition.

## Flattened simplex tensors and the actual prime read

For any number of axes d≥2, let a tile be present if the d masks are pairwise disjoint and their ordinary sum is ≤S−r. Flatten along any bipartition into two nonempty groups. If two masks on one side overlap, their row or column is zero. Otherwise the row or column depends only on the union of its masks. Each union is represented by putting that mask on one axis and zeroes on all others, so delete duplicate rows and columns by subtracting a representative. **Every flattening has the same nonzero Smith entries A_r**, with only extra zero rows and columns. This gives a precise simplex/cuboid distinction: the whole dyadic no-cut cube is unit on its reduced board; an integer simplex cut changes the integral presentation.

Over F₂ the lost observer at r=2^a is multiplication by ∏_(b<a)(1+x_b), after the same row reflection. Equivalently it is the low-bit subset transform independently on each high-bit block, an involution. Removing only the final diagonal simply reverses the input parity vector in the board's original row coordinates. As a concrete actual-prime read, take the first 128 adjacent half-gaps starting at 3 and ending at 733, reduced mod 2. For a=0,…,6 the numbers of changed observer rows are 83,72,61,66,64,62,59. This is a parity projection on actual input, not an assertion that any lost observer row is an actual Gilbreath failure or that it carries a specified nonlinear comparison sign.

## Exact small-board replay (JavaScript)

Compare the predicted prime valuations with integral Smith elimination on all 28 choices 1≤m≤7 and 0≤a<m. Zero rows and columns at the edge of the padded matrix need not be included in numerical elimination. The input-prime replay compares each lost row by both formulas.

```js

function smith(B){
 const A=B.map(r=>r.map(BigInt)),n=A.length,F=[];
 for(let t=0;t<n;t++){
  let i=t,j=t;while(i<n){j=t;while(j<n&&!A[i][j])j++;if(j<n)break;i++;}
  if(i===n)break;
  [A[i],A[t]]=[A[t],A[i]];for(let r=0;r<n;r++)[A[r][j],A[r][t]]=[A[r][t],A[r][j]];
  for(;;){
   let found=false;
   for(let r=t+1;r<n;r++)if(A[r][t]){
    let q=A[r][t]/A[t][t];for(let s=t;s<n;s++)A[r][s]-=q*A[t][s];
    if(A[r][t])[A[r],A[t]]=[A[t],A[r]];found=true;break;
   }
   if(found)continue;
   for(let s=t+1;s<n;s++)if(A[t][s]){
    let q=A[t][s]/A[t][t];for(let r=t;r<n;r++)A[r][s]-=q*A[r][t];
    if(A[t][s])for(let r=t;r<n;r++)[A[r][s],A[r][t]]=[A[r][t],A[r][s]];
    found=true;break;
   }
   if(found)continue;
   for(let r=t+1;r<n&&!found;r++)for(let s=t+1;s<n;s++)if(A[r][s]%A[t][t]){
    for(let u=t;u<n;u++)A[t][u]+=A[r][u];found=true;break;
   }
   if(!found)break;
  }
  F.push(Number(A[t][t]<0n?-A[t][t]:A[t][t]));
 }
 return F;
}
function mat(R){return Array.from({length:R+1},(_,i)=>Array.from({length:R+1},(_,j)=>Number(!(i&j)&&i+j<=R)))}

function choose(n,k){if(k<0||k>n)return 0;let c=1;for(let j=1;j<=k;j++)c=c*(n-j+1)/j;return Math.round(c);}
function predicted(m,a){const v=m-a,A=1<<a,terms=[];for(let j=1;j<=Math.ceil(v/2);j++)terms.push(...Array(A*(choose(v,Math.floor(v/2)-j)+choose(v,Math.ceil(v/2)-j))).fill(j));return terms;}
function vp(j,p){let a=0;while(j%p===0){a++;j/=p;}return a;}
let cases=0;
for(let m=1;m<=7;m++)for(let a=0;a<m;a++){
 const f=smith(mat((1<<m)-1-(1<<a))),g=predicted(m,a);
 if(f.length!==g.length||f.length!==(1<<m)-(1<<a)*choose(m-a,Math.floor((m-a)/2)))throw Error('rank');
 for(const p of [2,3,5,7])if(f.map(v=>vp(v,p)).sort().join()!==g.map(v=>vp(v,p)).sort().join())throw Error('torsion');
 if(f.some(x=>x>1 && [2,3,5,7].reduce((y,p)=>y/p**vp(y,p),x)!==1))throw Error('unexpected prime');
 cases++;
}
function oddPrimes(n){let a=[3];for(let p=5;a.length<n;p+=2)if(!a.some(q=>q*q<=p&&p%q===0))a.push(p);return a}
const m=7,M=1<<m,p=oddPrimes(M+1),x=p.slice(1).map((v,i)=>((v-p[i])/2)%2),data=[];
for(let a=0;a<m;a++){
 let n=0;
 for(let u=0;u<M;u++){
  let diff=0;
  for(let d=0;d<1<<a;d++)if((d&u)===d)diff^=x[u^d];
  let y=0;const i=(M-1)^u;
  for(let j=0;j<M;j++)if(!(i&j)&&i+j>M-1-(1<<a))y^=x[j];
  if(y!==diff)throw Error('actual parity observer');n+=diff;
 }
 data.push(n);
}
if(cases!==28||data.join()!=='83,72,61,66,64,62,59'||p.at(-1)!==733)throw Error('census');
console.log({cases,data,endpoint:p.at(-1)});

```
