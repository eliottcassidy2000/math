# A period-four obstruction that no scalar marks can fix

The [three-phase exact diameter census](https://github.com/eliottcassidy2000/math/blob/b3f7c5586d68689bc0324a7a2c8375e7cde3974c/research/gilbreath-three-phase-exact-mark-diameter-and-realizable-stencils.md) asks about a fixed periodic mark read on every base. Changing the number of phases is not monotone: **period four is impossible through depth five, regardless of mark diameter, and five distinct phases cost more than three at every tested depth through eight.**

## A six-entry base that kills every period-four mark choice

Start with the increasing odd tape (1,3,11,23,27,29). Its absolute rows are
```
(2,8,12,4,2)
(6,4,8,2)
(2,4,6)
(2,2)
(0).
```
All comparisons before the last one are strict. On this branch the signed linear form for the last entry before taking absolute value is, up to an overall sign,
```
x_0 − x_1 − x_4 + x_5.
```
This can be checked by successively substituting the signs in the displayed rows; in particular the middle coefficients really vanish. Multiply the base by any sufficiently large admissible dilation and add arbitrary bounded marks of period four. The signs through depth four cannot change. The form already annihilates the base, and it annihilates the marks because x_0 and x_4 have the same mark and x_1 and x_5 have the same mark. Thus the last entry stays zero for every mark assignment, one fixed unperturbed witness working for all of them. This obstruction includes repeated marks and works under rotations.

## Exact small diameters at periods four and five

With distinct integer marks, up to translation:
```
depth                              2    3    4    5    6    7    8
period 4 minimum diameter          3    3    4    impossible at every later depth
period 5 minimum diameter          4    4    5    9   16   >30  >30
period 3 comparison                3    3    3    4    7    12   21
```
For example the period-five cyclic word (0,6,16,1,14) realizes the depth-six optimum. In contrast with period three, the order of the marks is enumerated; a cyclic phase is not an arbitrary permutation. The enumeration tests all frozen forms up to the indicated depth and all cyclic starting phases. Rotations can put the unique zero mark first, and reversing a dependency window preserves the signed-form ensemble up to an overall sign, so the code discards the redundant reversed representative. The exact equivalence with universal liftability is the [backward-realization argument](https://github.com/eliottcassidy2000/math/blob/b3f7c5586d68689bc0324a7a2c8375e7cde3974c/research/gilbreath-three-phase-exact-mark-diameter-and-realizable-stencils.md#why-the-finite-criterion-is-exact); the construction and necessity use any number of residue classes. The integer ratio bound specific to three phases is not used here.

Neither impossibility claims an obstruction on arbitrary nonperiodic corrections, and none implies anything about actual consecutive-prime realizations.

```cpp
#include <bits/stdc++.h>
using namespace std;int w[11][11],p;set<vector<int>> fresh; vector<vector<int>> taboo;
void visit(int n,int r){int *v=w[n];if(n==r){vector<int> c(p);for(int j=0;j<n;j++){c[j%p]-=v[j];c[(j+1)%p]+=v[j];}
 int g=0;for(int k:c)g=gcd(g,abs(k));if(g){for(int &k:c)k/=g;for(int k:c)if(k){if(k<0)for(int &d:c)d=-d;break;}}fresh.insert(c);return;}
 int *u=w[n+1];for(int h=0;h<1<<(n-1);h++){int last=v[0];u[0]=-last;for(int j=1;j<n;j++){int x=(h>>(j-1)&1)?-v[j]:v[j];u[j]=last-x;last=x;}u[n]=last;visit(n+1,r);}}
vector<int> a; vector<vector<int>> got;
void enumN(int i,int maxv,int used){if(i==p){if(!(used>>maxv&1)||a[1]>a.back())return;for(const auto &C:taboo)for(int j=0;j<p;j++){int s=0;for(int u=0;u<p;u++)s+=C[u]*a[(j+u)%p];if(!s)return;}got.push_back(a);return;}for(int k=1;k<=maxv;k++)if(!(used>>k&1)){a[i]=k;enumN(i+1,maxv,used|1<<k);}}
int main(){w[2][0]=-1;w[2][1]=1;for(int pp:{4,5})if((p=pp)){taboo.clear();a=vector<int>(p);for(int r=2;r<=8;r++){fresh.clear();visit(2,r);for(auto &x:fresh)taboo.push_back(x);cerr<<p<<" "<<r<<" "<<fresh.size()<<" ZERO="<<fresh.count(vector<int>(p))<<" ";got.clear();for(int M=p-1;M<=30&&got.empty();M++){enumN(1,M,1);if(!got.empty()){cerr<<M<<" count "<<got.size()<<" first=";for(int x:got[0])cerr<<x<<",";}}cerr<<"\n";}}}
```
