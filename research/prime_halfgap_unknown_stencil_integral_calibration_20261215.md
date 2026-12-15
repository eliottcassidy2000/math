# Reverse-engineering an unknown stencil from actual consecutive-prime gaps

The [Collatz inverse](https://github.com/eliottcassidy2000/math/blob/ee7e0c64f6d9fc72179010982881c870fdc05ec5/research/collatz_rule90_polynomial_obfuscation_exact_basin_inverse_20261214.md) fixes the stencil and solves for the input. Here the input is known and the stencil itself is hidden. It is a positive control for the [marked-read program](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/marked-read-frontiers.md), alongside the [integral height-loss obstruction](https://github.com/eliottcassidy2000/math/blob/d623f0100af33013a6e50a4e9b3f59b4fc6663b5/research/hadamard_absolute_shtuka_exact_evaluation_height_loss_20261214.md). This is not a construction of an absolute shtuka.

## One integral frame, every modulus

Write h_i=(p_(i+1)−p_i)/2 on consecutive odd primes. An unknown stationary linear stencil of known width w gives y_i=sum_(j=0)^(w−1)c_j h_(i+j). Every tail admits finitely many named output addresses with an **integer left inverse** recovering c. The same addresses and inverse work modulo every M, over completions, and even for coefficients in any abelian group. For a fixed prime ℓ, w named addresses suffice simultaneously at every ℓ-power and fewer cannot suffice even mod ℓ.

For fixed ℓ, use [Shiu's theorem on congruent consecutive-prime strings](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/strings-of-congruent-primes/72849BC6261272AEC21BBEA94E2CAFBE) to find w consecutive primes ≡1 mod 2ℓ in the tail. Follow that string to its first departure (there are infinitely many primes in another reduced class). The departure half-gap is a unit mod ℓ, and the preceding w−1 half-gaps are zero. In the w×w Hankel window starting w−1 places before departure, entries before the antidiagonal vanish mod ℓ and the antidiagonal is that unit. Thus its determinant is not divisible by ℓ. Start with the block for ℓ=2 and add blocks for the finitely many prime divisors of its determinant. The resulting determinants have gcd 1; if their Bézout weights are a_s then c=sum_s a_s adj(H_s)y_s. Integer coefficients ensure that recovery commutes with reduction. No uniform initial rank bound is claimed. Already for w=1, asking for one raw address with an integer inverse on every tail is equivalent to the infinitude of twin primes; the theorem is about a finite bank, not necessarily a unimodular submatrix of raw rows on every tail.

In particular the output ideal on every tail equals the coefficient ideal over Z. On b=h mod 2, distinct Rule 90 offset/depth pairs (a,d) give distinct entire tails: S^a(1+S)^d are distinct polynomials and their nonzero difference cannot annihilate a tail. However, arbitrarily long primes ≡1 mod 4 give identically zero finite prefixes at arbitrarily many offsets even for a known fixed depth. Thus there is no uniform finite prefix that distinguishes unbounded offset labels.

## Optimal eight-read calibration, ending at 109

The two contiguous blocks of eight reads starting at primes 43 and 317 have determinants 111 and −248 (their 16-prime spans end at 109 and 419 respectively), so they provide one sixteen-read Bézout certificate since −105·111−47·(−248)=1. But here one can keep just **eight** named reads and stop at **109**:

```
3, 11, 23, 37, 53, 59, 71, 73
```

An address p means the row of the next eight half-gaps starting at p. The read at 73 spans the consecutive quartet 101, 103, 107, 109. The square matrix has determinant −1; the inverse explicitly is

```
-3 -7 -16 9 8 10 -8 5
0 0 -2 0 1 1 -1 1
-3 -2 15 -1 -9 -3 7 -5
6 8 -1 -7 2 -6 0 1
-4 -6 -2 6 0 5 -1 0
-1 1 8 -2 -4 -3 4 -3
-1 1 9 -2 -5 -3 4 -3
5 4 -11 -2 7 0 -5 4
```

No fewer than eight reads recover arbitrary width-eight coefficients even mod 2. The same inverse works modulo 8, 9, 10 and 11. As a finite height check, among the 20 eligible rows with window endpoint ≤109, and requiring the address 73, exactly 64 eight-row subsets are unimodular. This witness minimizes both the largest absolute coefficient of the inverse (16) and the maximum absolute row sum (66); these are claims only within that finite marked family. Thus a real error at most e per input read yields coefficient sup error at most 66e on this chart. The test stencil (S−1)^7 yields the eight outputs -61, -41, 0, -35, 28, -67, -20, 26.

## Linear does not mean arbitrary polynomial

Modulo 3 on any pair of consecutive half-gaps after prime 3, two equal nonzero residues are impossible: their three consecutive prime positions would cover all three residue classes. Consequently **xy(x+y)** is an invisible width-two cubic, and **xy(xy+1)** an independent reduced quartic, even with all addresses known. They are nonzero functions on the full F3². All seven permitted pairs already occur between primes 5 and 59. On those actual data the kernel on reduced polynomial functions (degree at most two in each variable) is exactly their span: it is supported on the two forbidden points, where the two displayed functions are independent. No nonzero polynomial of total degree at most two is invisible on this data. Such a polynomial vanishing on both axes must be a multiple of xy, and the observed pair (1,2) eliminates that last direction. This is a precise boundary for the nonlinear extension, not a claim about the signed or unsigned Gilbreath wall.

## Replay

```js

function primes(N){const b=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!b[i]){if(i>2)p.push(i);for(let j=i*i;j<=N;j+=i)b[j]=1;}return p}
function det(A){A=A.map(r=>r.map(BigInt));let d=1n,s=1n;for(let k=0;k<A.length-1;k++){let j=k;while(j<A.length&&!A[j][k])j++;if(j===A.length)return 0n;if(j!==k){[A[j],A[k]]=[A[k],A[j]];s=-s;}const v=A[k][k];for(let a=k+1;a<A.length;a++)for(let b=k+1;b<A.length;b++)A[a][b]=(v*A[a][b]-A[a][k]*A[k][b])/d;d=v;}return s*A.at(-1).at(-1)}
const P=primes(419),h=P.slice(1).map((p,i)=>(p-P[i])/2),W=(w,i)=>h.slice(i,i+w);
const block=(w,i)=>Array.from({length:w},(_,j)=>W(w,i+j));

const assert=x=>{if(!x)throw Error("certificate")};
const starts=[3,11,23,37,53,59,71,73], matrix=starts.map(p=>W(8,P.indexOf(p))), U=[[-3,-7,-16,9,8,10,-8,5],[0,0,-2,0,1,1,-1,1],[-3,-2,15,-1,-9,-3,7,-5],[6,8,-1,-7,2,-6,0,1],[-4,-6,-2,6,0,5,-1,0],[-1,1,8,-2,-4,-3,4,-3],[-1,1,9,-2,-5,-3,4,-3],[5,4,-11,-2,7,0,-5,4]];
assert(det(matrix)===-1n);
assert(det(block(8,P.indexOf(43)))===111n&&det(block(8,P.indexOf(317)))===-248n);
for(let i=0;i<8;i++)for(let j=0;j<8;j++)assert(U[i].reduce((s,v,k)=>s+v*matrix[k][j],0)===Number(i===j));
const c=[-1,7,-21,35,-35,21,-7,1];
assert(matrix.map(r=>r.reduce((s,x,j)=>s+x*c[j],0)).join()==="-61,-41,0,-35,28,-67,-20,26");
const K=P.slice(0,P.indexOf(109)-7).map((_,i)=>W(8,i)), r73=P.indexOf(73);
let n=0, tight1=Infinity,tight2=Infinity;
function search(S,i){
 if(S.length===7){
  const A=[...S,r73].sort((a,b)=>a-b).map(j=>K[j]),d=det(A);
  if(d!==1n&&d!==-1n)return;
  n++;let b1=0,b2=0;
  for(let j=0;j<8;j++){
   let weight=0;
   for(let k=0;k<8;k++){
    const z=Number(det(A.filter((_,t)=>t!==k).map(r=>r.filter((_,t)=>t!==j))));
    b1=Math.max(b1,Math.abs(z));weight+=Math.abs(z);
   }
   b2=Math.max(b2,weight);
  }
  tight1=Math.min(tight1,b1);tight2=Math.min(tight2,b2);
  return;
 }
 for(let j=i;j<=K.length-(7-S.length);j++)if(j!==r73)search([...S,j],j+1);
}
search([],0);assert(n===64&&tight1===16&&tight2===66);
const V=new Set();for(let i=1;i+1<h.length;i++)if(P[i+2]<=59)V.add([h[i]%3,h[i+1]%3].join());
assert([...V].sort().join(";")==="0,0;0,1;0,2;1,0;1,2;2,0;2,1");
```
