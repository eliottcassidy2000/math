# The polar cap-one triangle system: 50 erasures can stop peeling, but six seeds can suffice

The [8×8 Hamming tensor replay](https://github.com/eliottcassidy2000/math/blob/60159963b811ebd594e9e847d6988e9ad6829c79/04-computation/slack_seminar_hamming_8x8_first_peeling_ml_gap_20261210.cjs) distinguishes a locally stalled erasure pattern from one that cannot be recovered jointly. On the actual 81-vertex cap-one [Brouwer–Haemers graph](https://pure.uvt.nl/ws/files/996688/structur.pdf), there is an analogous **exact** separation:

- The smallest nonempty stall of triangle-by-triangle peeling erases **50** vertices. Every minimum stall leaves known points consisting of a nonzero quadratic sphere and its center.
- On the very same graph, **six** well-chosen known vertices suffice to recover every point by peeling, and five never suffice.
- The full triangle-parity matrix has trivial binary kernel, so every erasure set, including the minimum stall and even erasing everything, is uniquely recoverable from all the parity checks taken together.

This concerns reconstruction from marked old pages in an explicit cap-one graph, not the asymptotic Erdős #600 gap or a claim that the host is extremal.

## Turn peeling into exact closure in an affine geometry

Use F₃⁴ with Q(x)=x₁²+x₂²+x₃²−x₄². Its 270 old triangles are the affine lines in the ten projective isotropic directions. A known set C is closed exactly when no such line contains exactly two points of C. Two known values determine the third from the marked parity equation; a line with one known has two erased and cannot be peeled. Thus the smallest erasure stopping set is the complement of the largest **proper** closed set. The [binary-kernel calculation](https://github.com/eliottcassidy2000/math/blob/0420aeeb4bd1f2af6c767250f196a86018cff013/research/erdos600_triangle_parity_kernel_tensor_split_20261214.md) proves full column rank: a frequency survives only if its hyperplane avoids all isotropic directions, and none does. This explains why peeling may stall but linear uniqueness cannot fail. The assertion about all erasures assumes the parity checks themselves are known.

For any a∈F₃⁴ and c∈{1,2}, the set {a} union {x:Q(x−a)=c} has 31 points. Along an isotropic line the value of Q is affine in the line parameter, hence the sphere meets it in zero, one or three points. The added center is adjacent to none of the sphere points, so it creates no line with two known points. This proves the upper bound of 50 for a stopping erasure count without searching for a witness.

## Exact exclusion and classification

Translate any proper closed set so that 0 is absent. Use binary variables for membership; the forbidden pattern on every line is two ones and one zero. If two already assigned values sum to two, their third value must be one; if they sum to one, the third must be zero; otherwise assigning the third is unrestricted. In particular a line with one known one and two variables forces the two variables equal, while a line with one known zero forbids them both being one. Collapse the equalities into groups. Any conflict internal to an equality group forces the whole group zero. We may also partition the remaining conflict graph into cliques: at most one group in each clique can be chosen, giving the sum of their largest weights as an upper bound. Every step is exact. Branch on either value of one surviving group.

The following exhaustive replay rejects 32 known points, and at 31 finds exactly 100 closed sets excluding 0, every one a sphere plus center. The two branches do not overlap; at 31 filling unresolved variables with zero is a closed completion because no line with two assigned ones can have an unresolved third. A separate run with the clique-cover bound disabled found the same counts, visiting 26,222 and 30,144 search nodes instead. Translation double counting gives 100·81/50=162 global minimum stalls (each misses 50 possible translated origins). The code does not need a graph isomorphism quotient.

```cpp
#include <bits/stdc++.h>
using namespace std;
struct State{array<int,81> s;int n1=0,n0=0; State(){s.fill(-1);}};
array<vector<pair<int,int>>,81> ls;
vector<array<int,3>> lines;
array<array<int,4>,81> V;
long long nodes=0;
int mod(int x){x%=3;return x<0?x+3:x;}
bool assign(State &a,int x,int v){
 vector<pair<int,int>> q{{x,v}};
 for(int i=0;i<(int)q.size();i++){
   auto [u,w]=q[i]; if(a.s[u]!=-1){if(a.s[u]!=w)return false;continue;}
   a.s[u]=w; a.n1+=w; a.n0+=1-w;
   for(auto [y,z]:ls[u]){
     int b=a.s[y],c=a.s[z]; if(b==-1) {swap(y,z);swap(b,c);}
     if(b==-1)continue;
     if(c==-1){if(w+b>0)q.push_back({z,w+b==2});}
     else if(w+b+c==2)return false;
   }
 }
 return true;
}
int par[81]; int root(int v){while(par[v]!=v){par[v]=par[par[v]];v=par[v];}return v;}
int lim=31;
long long solutions=0, notSphere=0;
bool dfs(State a){
 nodes++;
 if(a.n0>81-lim)return false;
 if(a.n1>=lim){
   if(a.n1!=lim) throw runtime_error("larger set found");
   solutions++;
   bool found=false;
   for(int p=0;p<81&&!found;p++)if(a.s[p]==1)for(int k=1;k<=2&&!found;k++){
     bool ok=true;
     for(int x=0;x<81;x++){int q=0;for(int i=0;i<4;i++){int h=mod(V[x][i]-V[p][i]);q+=(i==3?-1:1)*h*h;}
       if((a.s[x]==1)!=(x==p||mod(q)==k)){ok=false;break;}
     }
     found=ok;
   }
   if(!found)notSphere++;
   return false;
 }
 iota(par,par+81,0);
 for(auto L:lines){
  if(a.s[L[0]]==1)swap(L[0],L[2]);if(a.s[L[1]]==1)swap(L[1],L[2]);
  if(a.s[L[2]]==1&&a.s[L[0]]<0&&a.s[L[1]]<0){par[root(L[0])]=root(L[1]);}
 }
 array<int,81> W{};vector<int> reps;array<bitset<81>,81> K;int deg[81]={};
 for(int i=0;i<81;i++)if(a.s[i]==-1){int j=root(i);if(!W[j]++)reps.push_back(j);}
 vector<int> force;
 for(auto L:lines){
  if(a.s[L[0]]==0)swap(L[0],L[2]);if(a.s[L[1]]==0)swap(L[1],L[2]);
  if(a.s[L[2]]==0&&a.s[L[0]]<0&&a.s[L[1]]<0){
   int i=root(L[0]),j=root(L[1]);
   if(i==j)force.push_back(i);
   else if(!K[i][j]){K[i][j]=K[j][i]=1;deg[i]++;deg[j]++;}
  }
 }
 if(!force.empty()){
  vector<int> add0;for(int x:force)for(int j=0;j<81;j++)if(a.s[j]<0&&root(j)==x)add0.push_back(j);
  for(int j:add0)if(!assign(a,j,0))return false;
  return dfs(a);
 }
 // Disjoint cliques of the remaining conflict graph give certified caps.
 auto order=reps;
 sort(order.begin(),order.end(),[&](int i,int j){return W[i]!=W[j]?W[i]>W[j]:deg[i]>deg[j];});
 vector<bitset<81>> covers;
 int ub=0;
 for(int x:order){
  int i=0;for(;i<(int)covers.size();i++)if((covers[i]&K[x])==covers[i]){covers[i][x]=1;break;}
  if(i==(int)covers.size()){bitset<81> b;b[x]=1;covers.push_back(b);ub+=W[x];}
 }
 if(a.n1+ub<lim)return false;
 int x=-1,score=-1;for(int j:reps){
 int ss=7*W[j]+4*deg[j];
 if(ss>score){x=j;score=ss;}
 }
 if(x<0)return false;
 auto b=a;if(assign(b,x,1)&&dfs(b))return true;
 if(assign(a,x,0)&&dfs(a))return true;
 return false;
}
int main(){
 for(int i=0;i<81;i++)for(int j=0,k=i;j<4;j++,k/=3)V[i][j]=k%3;
 for(int x=0;x<81;x++)for(int y=x+1;y<81;y++){
 int q=0,z=0,h=1;for(int i=0;i<4;i++,h*=3){int b=mod(V[x][i]-V[y][i]);q+=(i==3?-1:1)*b*b;z+=h*mod(-V[x][i]-V[y][i]);}
 if(mod(q)||z<y)continue;
 lines.push_back({x,y,z});
 ls[x].push_back({y,z});ls[y].push_back({x,z});ls[z].push_back({x,y});
 }
 State s;assign(s,0,0);
 cout<<"lines "<<lines.size()<<endl;
 for(int k:{32,31}){
   lim=k;nodes=solutions=notSphere=0;dfs(s);
   cout<<"target "<<lim<<" nodes "<<nodes<<" solutions "<<solutions<<" notSphere "<<notSphere<<endl;
   if(solutions!=(lim==31?100:0)||notSphere) return 2;
 }
}
```

## Exact best-case seed size

For five initial vertices, translate one chosen vertex to 0. Test every selection of four other points by queuing each newly known point and adding the third of each line on which it has a known partner. The largest closure from any of the **1,581,580** translated five-point sets has only 20 points. Six points at addresses (0,58,24,39,29,9), with base-three digits giving the four coordinates in increasing place-value order, close to all 81. Since closure is monotone, the five-point exclusion rules out smaller seeds as well.

```cpp
#include <bits/stdc++.h>
using namespace std;
struct State{array<int,81> s;int n1=0,n0=0; State(){s.fill(-1);}};
array<vector<pair<int,int>>,81> ls;
vector<array<int,3>> lines;
array<array<int,4>,81> V;

int mod(int x){x%=3;return x<0?x+3:x;}
int count(const vector<int>& seed){
 bool a[81]={};int t=0,r=0,Q[81];
 for(int x:seed)if(!a[x]){a[x]=1;Q[t++]=x;}
 while(r<t){
  int x=Q[r++];
  for(auto[y,z]:ls[x]){
    if(a[y]&&!a[z]){a[z]=1;Q[t++]=z;}
    if(a[z]&&!a[y]){a[y]=1;Q[t++]=y;}
  }
 }
 return t;
}
int main(){ for(int i=0;i<81;i++)for(int j=0,k=i;j<4;j++,k/=3)V[i][j]=k%3;
 for(int x=0;x<81;x++)for(int y=x+1;y<81;y++){
 int q=0,z=0,h=1;for(int i=0;i<4;i++,h*=3){int b=mod(V[x][i]-V[y][i]);q+=(i==3?-1:1)*b*b;z+=h*mod(-V[x][i]-V[y][i]);}
 if(mod(q)||z<y)continue;
 lines.push_back({x,y,z});
 ls[x].push_back({y,z});ls[y].push_back({x,z});ls[z].push_back({x,y});
 }

long long tested=0;int peak=0;
 for(int a=1;a<81;a++)for(int b=a+1;b<81;b++)for(int c=b+1;c<81;c++)for(int d=c+1;d<81;d++){
  tested++;peak=max(peak,count({0,a,b,c,d}));
 }
 int six=count({0,58,24,39,29,9});
 cout<<tested<<" "<<peak<<" "<<six<<endl;
 if(tested!=1581580||peak>=81||six!=81)return 1;
}
```

## Three historical checks that changed the search

- [Hamming tensor erasure replay](https://github.com/eliottcassidy2000/math/blob/60159963b811ebd594e9e847d6988e9ad6829c79/04-computation/slack_seminar_hamming_8x8_first_peeling_ml_gap_20261210.cjs): compare the local stall predicate and the full rank rather than infer one from the other. In the polar graph the latter has no kernel at all, so geometry, not ambiguity, sets the threshold.
- [October Collatz refinement floors](https://github.com/eliottcassidy2000/math/blob/5cf951f8026567493d272f4593620871fefcc465/05-knowledge/results/collatz_refinement_floor_shadows_20261005.md): a finite branch predicate and a completed closure are different observations. Here only the finished queue can certify full propagation from a seed; counting just the first firing round would be a different test.
- [July marked packet partner proof](https://github.com/eliottcassidy2000/math/blob/c348170fd7158ae032f137b281c82f9bdb1277ac/07-reflections/fibonacci-boxes-farey-and-the-k4-matching-triple-opus-20260728.md): the choice of partner within a block matters; in a polar triangle the exposed page is exactly one marked partner, and it is adjacency rather than an equal quadratic label that authorizes the move. No arithmetic identity from that proof is asserted for the graph.

The [product-parity atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/783c02ed22072dddcf7ceda300960ccbefeabe22/concepts/joint-switch-legality/README.md) suggests a next step. In tensor powers the joint kernel is still zero, and a cylinder over a minimum base stall gives an upper bound of 50·81^(k−1) on the first stall. No claim is made that every first stall upstairs is cylindrical.
