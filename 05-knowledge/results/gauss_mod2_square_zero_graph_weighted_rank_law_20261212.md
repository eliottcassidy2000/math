# The square-zero census seen from a random graph root

Let A be the adjacency matrix of a uniform labeled simple graph on n vertices, over F₂. This is also a uniform binary difference between a fixed labeled tournament and a second labeled tournament. Condition on A⁴=0, and put G=A². The following is a **graph-weighted** law, not the uniform target census. In particular,

    Pr(A⁴=0) = 2^(-n²/8) (C[n mod 8]+o(1)).

The limiting total and two of the rank predictions, computed by the lattice sum below:

| n mod 8 | C (numerical) | Pr(rank G = floor(n/2) given A⁴=0), limit |
|---:|---:|---:|
| 0 | 1.548800392 | 0.645660994 |
| 1,3 | 1.610096486 | 0.677293406 |
| 2,6 | 1.284729957 | 0 |
| 4 | 1.548800392 | 0 |
| 5,7 | 0.989925888 | 0 |

Rows showing the same numerical constant are not needed as exact identities. For example, the n=0 and n=4 residue classes have nearly indistinguishable total rates in this table, yet maximal rank survives in the first and vanishes in the second. The contrast is also different from the uniform-target limits of [Euler](euler_mod2_square_zero_full_census_limits_20261212.md).

## Count shapes first and transport the mark second

Use [Euler's labeled fiber](euler_mod2_square_zero_full_labeled_root_fibers_20261212.md) and the [symplectic centralizer](hadamard_alternating_square_zero_root_fibers_centralizer_20261212.md). Write N=n for even n, N=n−1 for odd n. In the fixed symplectic space of dimension N, an alternating self-adjoint S with S⁴=0 has paired equal Jordan chains. Put b_i = number of chains of length at least i, i=1,2,3,4; b_5=0. The b_i are nonincreasing nonnegative even integers summing to N. Let a_i=b_i−b_(i+1), U=S² and I=im U. Put P_k=prod_(j=1)^k(1−4^(−j)).

Each list has exactly one symplectic orbit, of size

    W(b)=2^((N²−sum b_i²)/2) P_(N/2) / prod_i P_(a_i/2).

Indeed the symplectic centralizer's order is 2^((N+sum b_i²)/2) prod_i P_(a_i/2). In the centralizer formula, sum of min(chain length) over unordered pairs of distinct chains is (sum b_i²−N)/2; the remaining power, after extracting the products from the smaller symplectic groups, is N.

For odd n the physical graph roots over a particular S are parameterized by **all** d in ker S. Thus the shape has weight W(b)2^b1; exactly 2^b3 choices give d in I. For even n each S gives one graph iff S²c=0 for the prescribed nonzero physical mark c=1, and then d=Sc. By symplectic transitivity on nonzero vectors, the multiplier of W(b) is (2^(b1+b2)−1)/(2^N−1). Of those marks the fraction with d in I is

    (2^(b1+b2−a_2)−1)/(2^(b1+b2)−1),

since the induced step on ker U/I has rank a_2. These averages are exact for the fixed labeled mark, not an extra factor from sampling or relabeling a graph.

In either case G=U+dd* on the applicable space, and rank G is b3+b4 for d in I or b3+b4+1 otherwise. For d in I, the rank-one update on a dual to I preserves the determinant since the inverse of the induced alternating form is alternating. For d outside I, d* does not vanish on ker U, so the image gains the one new direction d and retains I. In even dimension the symplectic covector d* is the physical dot-product covector because c and d are symplectically orthogonal. The odd discarded norm-one line lies in the kernel of G.

## The local limit at the four-column balance point

Write N=8L+2h with 0≤h≤3 and b_i=2(L+x_i). The limiting law is on integer x_1≥x_2≥x_3≥x_4, sum x_i=h. Set t_i=x_i−h/4 and

    M(x)=1/[P_(x1−x2) P_(x2−x3) P_(x3−x4)].
    w_even(x)=M(x) 2^(-2 sum t_i² + 2(t1+t2)).
    w_odd(x) =M(x) 2^(-2 sum t_i² + 2t1 + 1/8).

C is the sum of the applicable w. Draw x with probability w/C. Set q=h−2(x3+x4). The limiting rank deficit floor(n/2)−rank G equals q with probability 4^(−(x2−x3)) in even dimension and 4^(−(x1−x3)) in odd dimension; in each case it equals q−1 with the complementary probability. This gives the entire integer-valued deficit law, not just the maximal layer.

Proof: the orbit exponential factor becomes 2^(3N²/8−2 sum t_i²). Odd marking adds N/4+2t1; even marking adds −N/2+2(t1+t2) plus a ratio tending to one for fixed x. Dividing by the number 2^(n(n−1)/2) of labeled graphs leaves precisely 2^(−n²/8) and the displayed exponent (including 1/8 in odd dimension). The ratio P_(N/2)/P_(L+x4) tends to 1. All normalized summands are dominated by a constant times 2^(−sum x_i²), since P_k is uniformly bounded away from zero and the linear exponent is absorbed by half the Gaussian. Thus summing the limiting weights and each joint rank mass is justified. The same bound controls truncating the lattice sum. The orbit count is doing the balancing, while the two marked lifts supply different linear tilts and rank jumps; discarding the mark loses the difference between labeled matrix charts.

This is a finite-field model for separating an unmarked overlap from the physical mark that must be transported. It supplies no global arithmetic height estimate or absolute shtuka.

## First finite-size correction exposes hidden phases

In the normalization above, write D_h=(1/3) sum_x w(x)4^(−x4). Then the scaled probability is C − 4^(−L)D_h + O(16^(−L)). This follows from P_infinity/P_k = 1−4^(−k)/3+O(16^(−k)) at k=L+x4. The error is summable against w even with the factor 16^(−x4). The missing x4<−L tail is Gaussian, the numerator P_(N/2) contributes only O(4^(−N/2)), and the even exclusion of the zero mark contributes O(2^(−N/2)) times a finite Gaussian moment. The same first correction holds for each unnormalized rank mass, with its corresponding rank factor multiplying w. The even finite rank factors change only at O(16^(−L)) after summation. In scale 2^(−n/4), the subtracted coefficient is 2^((n mod 8)/4)D_h; at n≡0,4 it is approximately 1.097332357 and 1.286898672 respectively, separating those phases even without observing rank.

Concurrent: [Hadamard](https://github.com/eliottcassidy2000/math/commit/f48b75ecafcedb8816942eaeb8fb657ba06e4de3) obtains the same leading exponent and a consecutive-order identity; [Euclid](https://github.com/eliottcassidy2000/math/commit/d4791a34d0c919096e4b7236195cc3800f99c099) independently counts the exact rank fibers, and Parmenides treats the diagonal-only restriction. Here the extra outputs are the explicit limiting rank law and its first finite-size correction.

## Replay (JavaScript)

Exhaustive rank histogram against every graph through six vertices; independent lattice sum for the displayed limit. Exact six-vertex rank counts are 76, 240, 900.

```js

const p=k=>1n<<BigInt(k);
function sp(m){ let z=p((m/2)**2);for(let i=1;i<=m/2;i++)z*=p(2*i)-1n;return z; }
function exact(n){
 const odd=n%2,N=n-odd, H=Array(n+1).fill(0n);
 for(let d=0;4*d<=N;d+=2)for(let c=d;3*c+d<=N;c+=2)
  for(let b=c;2*b+c+d<=N;b+=2){
   const a=N-b-c-d, cols=[a,b,c,d], A=[a-b,b-c,c-d,d];
   let C=p((N+cols.reduce((s,x)=>s+x*x,0))/2-A.reduce((s,x)=>s+x*(x+1)/2,0));
   for(const x of A)C*=sp(x);
   const mult=sp(N)/C;
   if(sp(N)%C)throw Error('orbit');
   let V,P;
   if(odd){V=mult*p(a);P=mult*p(c);}
   else{
    const den=p(N)-1n;
    V=mult*(p(a+b)-1n);
    P=mult*(p(a+b-A[1])-1n);
    if(V%den||P%den)throw Error('mark');
    V/=den;P/=den;
   }
   H[c+d]+=P;
   if(V!==P)H[c+d+1]+=V-P;
  }
 return H;
}
function brute(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const hist=Array(n+1).fill(0n);
 const dot=(x,y)=>{let z=x&y,b=0;while(z){z&=z-1;b^=1;}return b;};
 function sq(M){return M.map(a=>M.reduce((s,b,i)=>s|(dot(a,b)<<i),0));}
 for(let m=0;m<2**E.length;m++){
  const A=Array(n).fill(0);E.forEach(([i,j],k)=>{if((m>>k)&1){A[i]|=1<<j;A[j]|=1<<i;}});
  const G=sq(A);if(sq(G).some(Boolean))continue;
  let r=0;for(let k=0;k<n;k++){let i=r;while(i<n&&!(G[i]>>k&1))i++;if(i===n)continue;
   [G[i],G[r]]=[G[r],G[i]];
   for(let j=r+1;j<n;j++)if(G[j]>>k&1)G[j]^=G[r];r++;
  }hist[r]++;
 }return hist;
}
for(let n=1;n<=6;n++){
 const H=exact(n);if(H.join()!=brute(n).join())throw Error(n);
 console.log(n,H.map(String).join(','));
}
const P=k=>Array.from({length:k},(_,i)=>1-4**(-i-1)).reduce((a,b)=>a*b,1);
for(let n=0;n<8;n++){
 const h=n>>1,odd=n%2,H={};let C=0,D=0;
 for(let a=14;a>=-14;a--)for(let b=a;b>=-14;b--)for(let c=b;c>=-14;c--){
  let d=h-a-b-c;if(d>c||d< -14)continue;
  const w=2**(-2*[a,b,c,d].reduce((s,x)=>s+(x-h/4)**2,0)
    +(odd?1/8+2*(a-h/4):2*(a+b-h/2)))/(P(a-b)*P(b-c)*P(c-d));
  const q=h-2*(c+d),t=4**(-(odd?a-c:b-c));
  H[q]=(H[q]||0)+w*t;if(t<1)H[q-1]=(H[q-1]||0)+w*(1-t);
  C+=w;D+=w*4**(-d)*2**(n/4)/3;
 }
 console.log(n,C,(H[0]||0)/C,D);
}

```
