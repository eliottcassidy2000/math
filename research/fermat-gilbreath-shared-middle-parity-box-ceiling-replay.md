# Three-input overlap bounds for the actual Gilbreath array

Let D be adjacent absolute difference and let the top row consist of the half-gaps between consecutive odd primes starting at 3. Gilbreath follows if the first half-gap entry stays binary at every depth: when the leading unnormalized entry is 1, its next value is |1−2a|, which equals 1 exactly for a in {0,1}.

## A shared parent is not two independent tolerances

Represent an unknown nonnegative entry of known parity by the box [L,U] in steps of two. If only its upper bound is known use L=U mod 2. Exact parity propagates by XOR. The single-step upper rule for two such parity-to-upper boxes is max(U_left−L_right,U_right−L_left).

For three independent input boxes X,Y,Z, the exact two-step upper bound is the maximum over y in Y of

    max( far(y,X) − near(y,Z), far(y,Z) − near(y,X) ).

For fixed y, the two distances are independently selectable but the same y enters both. Here far is the larger distance to the two endpoints; near is distance to the parity grid. On the fixed-parity y-grid, near(y,Z) is linear below Z, constant on the part between its endpoints, and linear above. On each of these ranges the corresponding difference is convex, so the maximum occurs at one of the endpoints of the y-grid or a nearest grid point on either side of an endpoint of Z. Swap X,Z for the other term. This gives a constant-size exact calculation. It strictly improves independent propagation; for boxes X=Z={0}, Y={0,2}, the two children each allow 2 but their difference is identically zero.

## A longer test for hitting the ceiling

The underlying maximum-loss observation is [Chase et al., Lemma 3.2](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf#page=5). In a cone capped at H>0, an apex equal to H requires all its base sites to have value in {0,H}. To see it directly, one parent must equal H and the other must equal zero. By induction all sites of the first parent's base are multiples of H; the other parent's base differs by a single endpoint. If that endpoint were not a multiple of H, its residue would survive up its extreme path, up to sign, and the second parent could not be zero. Conversely with base alphabet {0,H}, divide by H and evolve by Pascal XOR.

Thus the test for attaining H in an independent capped product box is exact: every box must meet {0,H}, and some assignment of those choices must give odd Pascal sum. For even H this requires all base parities even and at least one active binomial position admitting H. For odd H, every odd input must admit H and the target parity must be odd. At dyadic age the active binomial positions are just the endpoints. If one of these tests fails, a current bound H of the correct parity can fall to H−2 provided the older cone has cap at most H. Without the older-cone cap the inference is invalid.

## Consecutive primes below 100,000

9590 half-gaps from 3 through 99,991, with column i and depth t zero-based. At each cell compute the single-step projected bound. The second envelope also checks the exact independent-box height two steps earlier. The multiscale envelope then checks the ceilings at ages 4, 8, 16, 32, in that order. It uses its own past bounds, not the exact height array. We run the exact array independently as a comparison.

| Method | First nonbinary left bound | First wholly binary row | Cells i<3t, t>0 left with bound >1 |
|---|---:|---:|---:|
| Exact heights | none | 64 | 0 |
| One-step parity box | 8 | none | 34,487,933 |
| Two-step shared-middle box | none | 8,675 | 16,648,656 |
| Add dyadic ceiling tests | none | 4,447 | 5,558,990 |

The shared-middle box alone certifies the finite left wall even though it loses large amounts of information in the interior. This is a test of the envelope, not a record prime cutoff and not a proof of the infinite wedge. In the synthetic tape (1,1,2,4), the exact depth-three wall is 0 while the two-step upper bound is 2. The corresponding increasing prime labels 3,5,7,11,19 skip 13. The proof target is not more synthetic crown capacity: it is identifying enough actual cross-row dependencies to prevent such false walls or certifying a genuinely safe earlier strip without computing all its heights.

## Replay

Compile the following C++17 and run without arguments. Four output rows are indexed by the table above. The exact array is used only in the independent assertions and reporting. The naive replay is quadratic in the number of input gaps.

```cpp
#include <bits/stdc++.h>
using namespace std;
int two(int X,int Y,int Z){
 int l[3]={X&1,Y&1,Z&1},u[3]={X,Y,Z},m=0;
 for(int j:{0,2}){
  int k=2-j;
  auto eval=[&](int y){int d=y<l[k]?l[k]-y:y>u[k]?y-u[k]:(y-l[k])&1;
    m=max(m,max(abs(l[j]-y),abs(u[j]-y))-d);};
  eval(l[1]);eval(Y);
  for(int z:{l[k],u[k]})for(int delta:{-1,1})eval(clamp(z+delta*((z-l[1])&1),l[1],Y));
 }
 return m;
}
int project(int x,int y){return max(x-(y&1),y-(x&1));}
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):100000;
 vector<bool> comp(n);
 for(int x=2;x*x<n;x++)if(!comp[x])for(int y=x*x;y<n;y+=x)comp[y]=true;
 vector<int> g;int last=3;
 for(int x=5;x<n;x+=2)if(!comp[x]){g.push_back((x-last)/2);last=x;}
 int N=g.size(), K=33;vector<vector<int>> R(K,g);
 vector<int>E=g,A=g,B=g,F=g,C=g,D=g,Prev=g;
 long long falsecells[4]={};int firstwall[4]={-1,-1,-1,-1},cold[4]={-1,-1,-1,-1};
 for(int t=1;t<N;t++){
   int maxima[4]={}; auto& out=R[t%K];auto& q=R[(t-1)%K];auto& P=R[(t+K-2)%K];
   for(int i=0;i<N-t;i++){
     F[i]=abs(E[i+1]-E[i]); C[i]=project(A[i],A[i+1]); D[i]=project(B[i],B[i+1]);
     int v=project(q[i],q[i+1]);
     if(t>=2){if(v>1)v=min(v,two(P[i],P[i+1],P[i+2]));}
     if(t>=2&&D[i]>1)D[i]=min(D[i],two(Prev[i],Prev[i+1],Prev[i+2]));
     for(int s:{4,8,16,32})if(t>=s&&v>1){
       auto& W=R[(t-s)%K]; int mx=0; bool bad=false;
       for(int j=i;j<=i+s;j++){const int h=W[j];mx=max(h,mx);if((h&1)&&(!(v&1)||h<v))bad=true;if(mx>v)break;}
       if(mx<=v&&(bad||(!(v&1)&&W[i]<v&&W[i+s]<v)))v-=2;
     }
     out[i]=v;
     int vals[]={F[i],C[i],D[i],v};
     for(int k=0;k<4;k++){
       assert(vals[0]<=vals[k]);assert(vals[k]%2==vals[0]%2); if(k>=2)assert(vals[k]<=vals[k-1]);
       if(i<3*t&&vals[k]>1)falsecells[k]++;
       if(!i&&vals[k]>1&&firstwall[k]<0)firstwall[k]=t;
       maxima[k]=max(maxima[k],vals[k]);
     }
   }
   for(int k=0;k<4;k++)if(cold[k]<0&&maxima[k]<=1)cold[k]=t;
   E.swap(F);A.swap(C);Prev.swap(B);B.swap(D);
 }
 cout<<"N="<<N<<" last="<<last<<'\n';
 for(int k=0;k<4;k++)cout<<k<<" wedge="<<falsecells[k]<<" wall="<<firstwall[k]<<" cold="<<cold[k]<<'\n';
}

```
