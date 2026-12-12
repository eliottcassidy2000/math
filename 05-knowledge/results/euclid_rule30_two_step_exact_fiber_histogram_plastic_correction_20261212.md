# Two Rule 30 steps: the exact fiber histogram and the plastic-constant correction

This concerns labeled periodic rows, not the single-seed center column. [Littlewood's two-step pair calculation](https://github.com/eliottcassidy2000/math/blob/b06342257681e89ec96724ce043df00014b8bb19/05-knowledge/results/littlewood_rule30_two_step_collision_spectrum_20261212.md) shows that first collisions on tick two have the same leading count as tick one and records their Hamming overlap. The [signed tiles](https://github.com/eliottcassidy2000/math/blob/fa5219b95dd43de475a06a5c0001e83ee49b6bfc/05-knowledge/results/euclid_rule30_ring_inverse_signed_tilings_exact_fibers_20261212.md) and [fork rule](https://github.com/eliottcassidy2000/math/blob/a6e445930e03604812227e3cddc254715500b3fe/05-knowledge/results/euclid_rule30_periodic_inverse_towers_reset_fork_wave_20261212.md) give a small exact formula for the *unweighted* count and, more generally, the entire two-step fiber histogram.

## The two exceptional fork types

Let A_n count mixed outputs with two one-step predecessors but only one two-step predecessor, and B_n the mixed outputs with two one-step predecessors and three two-step predecessors. Every other mixed one-step fork stays a two-predecessor row at two steps.

The fork rule says that if the first tiling has a b=0 tile, both parents contain a reset. Otherwise all tiles are 1 0^k 11. One parent has isolated ones and always has a unique predecessor; the other has 1-runs of length k+1 with gaps of exactly two zeros. This other parent has a tiling iff every k is 1 or 2 mod 3. Its tilt is odd iff the number of k=1 mod 3 tiles is odd. Thus A and B are exactly the odd and even halves of the same cyclic tiling count.

For formal series in z let

    P(z)=(z^4+z^5)/(1−z³),     Q(z)=(−z^4+z^5)/(1−z³),
    T(W)=−z (d/dz) log(1−W(z)).

Then

    Σ A_n z^n = (T(P)−T(Q))/2,
    Σ B_n z^n = (T(P)+T(Q))/2.

The derivative counts labeled sites. Given m tiles, a tiling with one distinguished start has m choices for the mark, and an ordered list of m tiles has n choices of physical start on a labeled row of width n. This gives n/m times the coefficient of W^m; the signed version is identical. The mixed tiling is unique, so no output is multiply counted.

## Exact two-step histogram

Write N_j for the one-step counts and I=1_(3 divides n). Write M_j for the counts at two steps. Then

    M_0 = 2 N_0 − A_n − 1 + I,
    M_2 = 2 N_2 − A_n − 2 B_n − 1 − I,
    M_3 = B_n + I,
    M_5 = I,
    M_4 = 0.

M_1 is the complement to 2^n; all higher fibers are absent. In particular 5 is attained precisely by the all-zero word at widths divisible by three, and there is never a four-point fiber.

To see the bookkeeping, partition possible intermediate rows x by the one-step fiber of their image y=F(x). Over mixed one-step forks, A_n intermediate rows have no parent, B_n have two, and all others have one. Over y=all zero, the two intermediate rows are all zero (two parents) and all one (zero or three). Over the sole three-point fiber y=all one, when I=1, the three intermediate rows are rotations of 100 repeated, and each has just one parent. Every remaining intermediate row lies in a one-point fiber of its image, so its own parent count is exactly the two-step count of that image. This partitions all labeled intermediate rows without collision ambiguity.

The unordered pairs first colliding on tick two therefore number exactly

    N_2 + B_n − A_n − 1 + 9 I.

This follows by summing choose(j,2) in the histogram and subtracting the one-step sum N_2+3I. It obtains the unweighted headline without a large product transfer; it does not replace Littlewood's marked Hamming calculation.

## A second exponential scale

The positive denominator of 1−P is 1−z³−z⁴−z⁵=(1+z²)(1−z²−z³). Its nearest zero is the inverse of the plastic constant ψ, the positive root of ψ³−ψ−1=0, about 1.324718. This zero is simple and unique on its modulus: the positive tile lengths include 4 and 5. The signed denominator has no zero at the same or smaller modulus. Equality in the triangle bound on the absolute tile weights would require unit phases making the signed contributions for lengths 4 and 7 both +1, forcing a cube root of unity to have fourth power −1, which is impossible. The remaining poles and the 1−z³ denominator are farther away. The log derivative of the simple nearest zero contributes ψ^n with coefficient one. Therefore

    A_n ~ B_n ~ ψ^n/2.

The dominant exceptional-row scale is still ρ^n, with ρ≈1.69562 from the one-step rule. The plastic constant measures only the special forks whose number of ancestors changes on tick two. There is no identification here with an arithmetic conjecture.

## Replay

Compare the formulas to every literal two-step labeled ring computation through width 14.

```js

function cycles(n,signed){
 let v=new Int32Array(n+1);v[0]=1;let ans=0;
 for(let m=1;m*4<=n;m++){
  const u=new Int32Array(n+1);
  for(let i=0;i<=n;i++)if(v[i])for(let L=4;L+i<=n;L++)if(L%3)u[i+L]+=v[i]*(signed&&L%3===1?-1:1);
  if((n*u[n])%m)throw Error("cyclic divisibility");
  ans+=n*u[n]/m;v=u;
 }
 return ans;
}
function S(n){const r=[0,1,1,7];for(let h=4;h<=n;h++)r[h]=r[h-1]+2*r[h-3];return r[n];}
const rows=[];
for(let n=1;n<=14;n++){
 const N=1<<n,F=new Uint16Array(N),a=[0,0,0,0,0,0],b=a.slice(), p1=new Uint8Array(N),p2=new Uint8Array(N);
 for(let x=0;x<N;x++)for(let i=0;i<n;i++)F[x]|=((x>>((i+n-1)%n)&1)^((x>>i&1)|(x>>((i+1)%n)&1)))<<i;
 for(let x=0;x<N;x++){p1[F[x]]++;p2[F[F[x]]]++;}
 for(let x=0;x<N;x++){a[p1[x]]++;b[p2[x]]++;}
 const I=+(n%3===0),u=cycles(n,false),v=cycles(n,true),A=(u-v)/2,B=(u+v)/2, n0=(S(n)+1)/2-I,n2=(S(n)+1)/2-3*I;
 if(a[0]!==n0||a[2]!==n2)throw Error("step1");
 const q0=2*n0-A-1+I,q2=2*n2-A-2*B-1-I,q3=B+I,q5=I,q1=N-q0-q2-q3-q5;
 if(b.join()!==[q0,q1,q2,q3,0,q5].join())throw Error(JSON.stringify({n,A,B,b}));
 let A2=0,B2=0;for(let x=1;x<N-1;x++)if(p1[x]===2){if(p2[x]===1)A2++;if(p2[x]===3)B2++;}
 if(A!==A2||B!==B2)throw Error("direct special counts");
 rows.push({n,A,B,step2:b});
}
console.log(rows);

```
