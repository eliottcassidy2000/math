# The optimal raw-fault carriers with exactly three to six Rule 90 marks

Use the [sparse-polynomial model and dummy-variable lift](https://github.com/eliottcassidy2000/math/blob/c37fe136acce65b1e2d881ce8deed20dcf31430a/research/heraclitus-rule90-raw-fault-dummy-variable-lift-reserve-four.md). For block size P=2^m, m≥k, find the maximum (over outputs with exactly k marks) of the minimum raw Hamming distance, omitting the invisible origin, to any output with fewer than k marks modulo constants. The answer is **3P/8 for k=3,4, and 5P/16 for k=5,6**. In all four cases the maximizers are exactly the k distinct one-bit addresses: their inverse-Pascal polynomial is parity of k coordinates. This is not a maximum over larger reserves.

## Why all nonlinear shapes lose

If any of the k marked addresses has at least two bits, delete that monomial. It is already a valid rival, at distance at most P/4, because that monomial is supported on at most one quarter of the cube. If the marked addresses consist of the constant and k−1 linear terms, split the last two linear terms off. Keep the other k−3 linear terms and add the product of the last two variables. The error polynomial on those two variables is 1+x+y+xy, supported on one quarter of the cube, and includes the origin. The distance is at most P/4−1. For k≥3 these cases exhaust all shapes other than pure parity.

The pure parity computation now needs only dimensions 3 through 6. The table shows full and punctured distances to fewer than k monomials. Since they coincide here, adding dummy variables multiplies the distances exactly.

| k | Rival polys on k variables | Full | Punctured |
|---:|---:|---:|---:|
| 3 | 37 | 3 | 3 |
| 4 | 697 | 6 | 6 |
| 5 | 41,449 | 10 | 10 |
| 6 | 8,303,633 | 20 | 20 |

For example, with five marks a closest rival has masks 3,12,21,26, so the loss of robustness is not explained just by deleting one of the linear marks. At k=4 the pure parity result and the shape exclusion give a global maximum for every m≥4. An independent enumeration on the 32-site block checked all 35,960 four-mark sets; exactly five attain 12, namely the choices of four out of the five one-bit addresses.

The deletion test is an exact shortcut for any k≥3: to prove a pure parity carrier uniquely optimal, it suffices to show its base punctured distance exceeds 2^(k−2). Compare the [raw-driver vs report-fault distinction](https://github.com/eliottcassidy2000/math/blob/f09b0d0486f6e500fcfab75405b05f50a16105ae/research/littlewood-gilbreath-source-fault-threshold-and-rule90-pullback.md) and the [named inverse-Pascal coordinate tests](https://github.com/eliottcassidy2000/abstract-structures/blob/04800ac01d822f92301bbbcbcbda9ab022711024/abstract-concepts/gilbreath-inverse-pascal-coordinate-fixed-adaptive-fault-budget.md). This result concerns exact parity carriers, not whether prime gaps realize them or cool the integer wall.

```c
#include <stdint.h>
#include <stdio.h>
uint64_t m[64],x[2];
int n,N,k,af[2],bp[2],path[6],u[2][6],count,seen[2];
void go(int lo,int depth,uint64_t y){
  count++;
  for(int z=0;z<2;z++){
    uint64_t r=x[z]^y;int w=__builtin_popcountll(r);if(w<af[z])af[z]=w;
    w-=r&1;if(w<bp[z]){bp[z]=w;seen[z]=depth;for(int j=0;j<depth;j++)u[z][j]=path[j];}
  }
  if(depth==k-1)return;
  for(int i=lo;i<N;i++){path[depth]=i;go(i+1,depth+1,y^m[i]);}
}
int main(){
 for(k=3;k<=6;k++){
  n=k;N=1<<n;
  for(int i=0;i<N;i++){m[i]=0;for(int j=0;j<N;j++)if((j&i)==i)m[i]|=UINT64_C(1)<<j;}
  x[0]=0;x[1]=m[0];
  for(int i=0;i<k;i++){x[0]^=m[1<<i];if(i<k-1)x[1]^=m[1<<i];}
  af[0]=af[1]=bp[0]=bp[1]=N;count=0;go(0,0,0);
  printf("k=%d checks=%d", k,count);
  for(int z=0;z<2;z++){printf(" A%d=%d B%d=%d : ",z,af[z],z,bp[z]);for(int j=0;j<seen[z];j++)printf("%d ",u[z][j]);}
  printf("\n");
 }
}
```
