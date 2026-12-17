# Depth nine needs diameter 43 for three universal Gilbreath phases

This extends [Kaczynski's realizable-stencil census through depth eight](https://github.com/eliottcassidy2000/math/blob/b3f7c5586d68689bc0324a7a2c8375e7cde3974c/research/gilbreath-three-phase-exact-mark-diameter-and-realizable-stencils.md), not the [arithmetic-progression-only Euclid clock](https://github.com/eliottcassidy2000/math/blob/2f03cefacb35d3c1c29ee45b0b9c745b44eabdf6/research/gilbreath-three-phase-arithmetic-progression-euclid-clock.md).

**Universal result at depth nine.** Among fixed period-three integer marks on arbitrary increasing odd base tapes, the least diameter is **43**, with exactly two sorted sets after translation: (0,4,43) and (0,39,43). They are reflections of one another. Insisting on a unit gap, i.e. (0,1,M) or its reflection, raises the least diameter to **45**. Compare the earlier diameter 21 at depth eight. Both thresholds concern a universal scalar mark with the base multiplied sufficiently to preserve strict inequalities; not a prime occurrence or a bound on the depth-one leading column.

## Exhaustive certificate

Use the cited exact equivalence between all realizable frozen sign stencils and universal nonvanishing. For each comparison depth r start with the row (-1,1). At a row of length n, assign signs to its last n−1 coordinates, then apply the transpose of the signed difference operator to extend by one coordinate. Fixing its first sign costs nothing: changing every sign negates the whole row, and a common sign has no effect on annihilation at any subsequent step. For the last pullback, from length r to r+1, there are no extra signs because the base tape is increasing. Group the resulting coefficients by index mod 3.

For each of the three phases a cancellation on (0,u,M) requires M/u = -b/c for its last two grouped coefficients b,c. Because all individual signs have disappeared mod 2 and the corresponding three-phase Rule 90 cycle is nonzero, a grouped stencil never vanishes identically; with zero coefficient on c a cancellation is therefore impossible for positive u. Store each positive reduced forbidden ratio across all depths seen. The largest entry needed in the ratio table is at most 2^r: a transpose pullback increases the total absolute coefficient sum by no more than two, and the initial sum is two. The allocated table in the replay is larger than this bound for r<=9.

At r=9 the depth-specific enumeration takes 2^28=268435456 sign vectors, without storing the final layer. The least admissible row of the accumulated table is M=43 with legal u=4 and u=39. For u=1 every M=2,...,44 is excluded, and M=45 survives. The lower bound applies to **every** diameter below 43 because each forbidden frozen sign pattern can be realized with a genuine top tie and strict lower comparisons, by the source's backward integration. The upper bound checks every phase including those for which the first three marks occur in reverse order, as an overall sign on the reversed operator does not affect zero. Repeated marks are no exception at depth nine: they already fail on an arithmetic progression by depth three.

## Exact replay

Compile as standard C++17. In the table the output `r leaves M:mark-list unit=bound` prints the cumulative ratio threshold at each depth. The depth-eight line is independently recovered as `8 2097152 21:4,17, unit=24`.

```cpp
#include <bits/stdc++.h>
using namespace std;const int LIM=2048;bool bad[LIM+1][LIM+1]; int w[11][11];long long leaves;
void visit(int n,int r){int K=1<<(n-1);int *v=w[n];if(n==r){int c[3]={0,0,0};for(int j=0;j<n;j++){c[j%3]-=v[j];c[(j+1)%3]+=v[j];}
 for(int k=0;k<3;k++){int b=c[(k+1)%3],d=c[(k+2)%3];if(b*d<0){int x=abs(b),y=abs(d),g=gcd(x,y);if(x<=LIM*g&&y<=LIM*g)bad[x/g][y/g]=1;}}
 leaves++;return;}
 int *u=w[n+1];for(int h=0;h<K;h++){int last=v[0];u[0]=-last;for(int j=1;j<n;j++){int x=(h>>(j-1)&1)?-v[j]:v[j];u[j]=last-x;last=x;}u[n]=last;visit(n+1,r);}}
int main(){w[2][0]=-1;w[2][1]=1;for(int r=2;r<=9;r++){leaves=0;visit(2,r);cerr<<r<<" "<<leaves<<" ";for(int M=2;M<=LIM;M++){vector<int>A;for(int a=1;a<M;a++){int g=gcd(a,M);if(!bad[M/g][a/g])A.push_back(a);}if(!A.empty()){cerr<<M<<":";for(int a:A)cerr<<a<<",";cerr<<" unit=";for(int u=2;u<=LIM;u++)if(!bad[u][1]){cerr<<u<<"\n";break;}break;}}}}
```
