# The sextic threshold is 42 even for arbitrary eight-subsets

[Littlewood's consecutive witness](https://github.com/eliottcassidy2000/math/blob/e83249a01405776560371fe2dc19c08ce4d33349/research/littlewood-gilbreath-sextic-exact-consecutive-threshold-42.md) proves sharpness at 41 sites for the consecutive test. Its unperturbed coefficients do not pass the all-subsets test: on indices (0,1,6,8,15,18,25,28) the board repeats 774875. A small coefficient perturbation preserves consecutive sharpness **and passes every one of the 95,548,245 eight-subsets**.

Set y₀=0, y₁=10000000000017, and use the second signed difference
`100000007 i⁴ −7605999707 i³ +195012999809 i² −1913325999561 i +5277058999323`
for i=0,…,38. It gives 41 strictly increasing sextic marks with y₄₀=618852219039640. The five coefficients were obtained by scaling Littlewood's quartic difference by one million and adding (7,293,−191,439,−677), in descending degree. No change to the kind of polynomial or its site set is needed.

The [42-site consecutive upper certificate](https://github.com/eliottcassidy2000/math/blob/7872f77521c9b76218b9fc4ddfff0ea61c190fd2/research/hardy-gilbreath-sextic-pointed-endpoint-polyhedra.md) already forces a bad subset, since consecutive eight-site selections are included among arbitrary ones. The exhaustive lower witness below therefore closes the arbitrary-subset version. It is a statement about polynomial templates, not actual consecutive primes or the leading Gilbreath wall.

## Exact replay

Depth-first increasing index selection enumerates each eight-subset exactly once. For each, compute seven positive gaps and all iterated absolute differences, and check all 28 entries by exact integer equality. Hash collisions are resolved by linear probing and do not stand in for equality. The table has 64 slots and at most 28 occupied per board; the 32-bit stamp cannot wrap in this enumeration. All differences are bounded by the largest initial gap on their board, so the signed arithmetic is within the 64-bit range. The exact output was `1 95548245 618852219039640` with exit code zero.

~~~cpp
#include <cstdint>
#include <iostream>
#include <cstdlib>
using namespace std;
using i64=int64_t;
i64 y[41],val[64];
uint32_t when[64], checked=0;
int a[8];
bool test(){
  i64 row[7];
  ++checked;
  for(int j=0;j<7;j++) row[j]=y[a[j+1]]-y[a[j]];
  for(int k=7;k>0;k--){
    for(int j=0;j<k;j++){
      i64 x=row[j];
      if(x<=0)return false;
      uint64_t h=(uint64_t(x)*11400714819323198485ULL)>>58;
      while(when[h]==checked){if(val[h]==x)return false;h=(h+1)&63;}
      when[h]=checked;val[h]=x;
    }
    for(int j=0;j+1<k;j++)row[j]=llabs(row[j+1]-row[j]);
  }
  return true;
}
bool walk(int d,int lo){
 if(d==8)return test();
 for(int i=lo;i<=41-8+d;i++){a[d]=i;if(!walk(d+1,i+1))return false;}
 return true;
}
int main(){
 const i64 c[]={100000007,-7605999707LL,195012999809LL,-1913325999561LL,5277058999323LL};
 y[0]=0;y[1]=10000000000017LL;
 for(int i=0;i<39;i++){i64 t=0;for(i64 u:c)t=t*i+u;y[i+2]=2*y[i+1]-y[i]+t;}
 for(int i=1;i<41;i++)if(y[i]<=y[i-1])return 2;
 bool ok=walk(0,0);cout<<ok<<" "<<checked<<" "<<y[40]<<"\n";if(!ok){for(int x:a)cout<<x<<" ";cout<<"\n";}
 if(!ok||checked!=95548245)return 1;
}
~~~
