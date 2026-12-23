# Exact full-binary-rank eight-square Ferrers tariff
Rotation 87/223, directory 000061, tree 391b95c323b8484a44eab09ddbce71e25100ce50. Read the abstract distinction between deciding a finite existence claim and supplying its witness; the investigation here is exclusively the ordinary combinatorial Ferrers edit problem. 

## Theorem
For binary 8×8 matrices of exact rank eight over F₂, the maximum minimum number of entry flips to a Ferrers matrix (after arbitrary row and column permutations) is **18**. Thus the exact maxima at ranks 0 through 8 are 0,0,16,18,20,20,20,19,18, by this census and [the prior rank stratification](https://github.com/eliottcassidy2000/math/commit/8e4a4e98155650f895a80528d07cb44ddc0f000f). Here rank one is 0 because its nonzero rows coincide, and rank zero is all zero. This is not the distributed Erdős #151 conjecture.

## Proof certificate
For a column word w in a fixed row order, its cost to a prefix of ones is wt(w)−max(0, max_j Σ_{i≤j}(2w_i−1)). Independently choose its best prefix; the result is a Ferrers board. Minimize the sum of these eight costs over 8! row orders. Transposition preserves the distance.

For each column weight r, average this cost over all row orders. The values r=0 through8 are 0,7/8,47/28,131/56,187/70,131/56,47/28,7/8,0. Therefore a hypothetical distance≥19 forces the summed averages of both row and column degree profiles to be ≥19. Full rank means some row and some column are odd (otherwise the all-ones vector lies in one kernel). Enumerate sorted profiles in [0,8]^8, exactly 75 survive these tests; no profile contains 0 or 8, since even seven optimal weight-four terms total <19. There are precisely 270 compatible unordered pairs of profiles of equal total size, including identical profiles. Do NOT reduce by global complement: it can lower binary rank.

For any prescribed ordered subset of k rows, average over all remaining row orders. Let T[k,r,v] be 840 times the conditional mean cost of a weight-r column with prefix v of length k; enumerate the 256 words. All denominators divide 840. For a feasible prescribed prefix, the sum of eight such terms must be at least 15960. Apply this necessary test to every ordering of every 2-,3-,4-row subset, as soon as those rows are present. Incremental Gaussian elimination discards dependent prefixes, since the completed matrix would be singular. Degree bounds discard prefixes that cannot meet the final column counts.

Within groups of equal row or column weight, choose a lexicographically least representative under the finite independent row/column permutations. In this representative both rows and columns are lexicographically sorted within their equal-degree groups: each inversion could be swapped to decrease the row-major string. While constructing rows, enforce exactly these necessary sorting conditions. This may retain duplicates but never loses a representative. For each survivor at depth8 directly test all row permutations. The replay visited **35,882,879** nodes and **735** complete candidate matrices: 69 in the (3,4,4,4,4,4,4,4) diagonal profile pair, 666 in the (4,4,4,4,4,4,4,5) diagonal pair; all other pairs have zero leaves. None have distance≥19. Lower witness, rows encoded with bit j at column j: [14,94,106,113,147,165,184,198]. Direct separate enumeration of all 40,320 orders gives distance18 and binary Gaussian elimination gives rank8.

## Connections
* [Marked six-bit Sudoku stack bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/sudoku-64-marked-tiling-smith-stack.md): the local Smith rank 27 versus rational rank64 is another precise measure of loss in a 64-address chart.
* [Fano incidence minimum degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fano-incidence-minimum-polynomial-degree-for-three-probes.md): the prior rank-three layer uses the same seven named binary points; here the full-rank extremizer cannot use those repeated projective directions.
* [Weighted 64-tiling Sudoku gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): separating the 8×8 address bank from the weighted count matrix matters; the theorem prices unweighted cell flips, not its Smith torsion.
* [Peer hidden binary matrix gluing](https://github.com/eliottcassidy2000/math/commit/d7ae9151dd402d8b5956c49475c0d4f9516564b3): an actual hidden 8×8 binary matrix at rank46 is a natural test for a stronger invariant than coarse Smith marginals. The new theorem distinguishes exact ranks via a nonlinear geometric distance but does not recover a hidden matrix from marginals.

## Reproducible C++17 census
Compile with g++ -O3 -fopenmp -std=c++17; OMP_NUM_THREADS=8. Final line: FINAL done 270 nodes 35882879 leaves 735 found 0. All arithmetic is integral. The 75 profile list can be independently produced by iterating nondecreasing degree tuples with an odd member and the displayed summed-average condition.

```cpp
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int T[9][9][256],cost[256],wt[256],rev[256];
vector<array<int,8>> profiles={{1,3,4,4,4,4,4,4},{1,4,4,4,4,4,4,4},{1,4,4,4,4,4,4,5},{2,2,3,4,4,4,4,4},{2,2,4,4,4,4,4,5},{2,3,3,3,3,4,4,4},{2,3,3,3,4,4,4,4},{2,3,3,3,4,4,4,5},{2,3,3,4,4,4,4,4},{2,3,3,4,4,4,4,5},{2,3,3,4,4,4,5,5},{2,3,4,4,4,4,4,4},{2,3,4,4,4,4,4,5},{2,3,4,4,4,4,4,6},{2,3,4,4,4,4,5,5},{2,3,4,4,4,5,5,5},{2,4,4,4,4,4,4,5},{2,4,4,4,4,4,5,5},{2,4,4,4,4,4,5,6},{2,4,4,4,4,5,5,5},{2,4,4,4,5,5,5,5},{3,3,3,3,3,3,3,4},{3,3,3,3,3,3,4,4},{3,3,3,3,3,3,4,5},{3,3,3,3,3,4,4,4},{3,3,3,3,3,4,4,5},{3,3,3,3,3,4,5,5},{3,3,3,3,4,4,4,4},{3,3,3,3,4,4,4,5},{3,3,3,3,4,4,4,6},{3,3,3,3,4,4,5,5},{3,3,3,3,4,5,5,5},{3,3,3,4,4,4,4,4},{3,3,3,4,4,4,4,5},{3,3,3,4,4,4,4,6},{3,3,3,4,4,4,5,5},{3,3,3,4,4,4,5,6},{3,3,3,4,4,5,5,5},{3,3,3,4,5,5,5,5},{3,3,4,4,4,4,4,4},{3,3,4,4,4,4,4,5},{3,3,4,4,4,4,4,6},{3,3,4,4,4,4,5,5},{3,3,4,4,4,4,5,6},{3,3,4,4,4,5,5,5},{3,3,4,4,4,5,5,6},{3,3,4,4,5,5,5,5},{3,3,4,5,5,5,5,5},{3,4,4,4,4,4,4,4},{3,4,4,4,4,4,4,5},{3,4,4,4,4,4,4,6},{3,4,4,4,4,4,4,7},{3,4,4,4,4,4,5,5},{3,4,4,4,4,4,5,6},{3,4,4,4,4,4,6,6},{3,4,4,4,4,5,5,5},{3,4,4,4,4,5,5,6},{3,4,4,4,5,5,5,5},{3,4,4,4,5,5,5,6},{3,4,4,5,5,5,5,5},{3,4,5,5,5,5,5,5},{4,4,4,4,4,4,4,5},{4,4,4,4,4,4,4,7},{4,4,4,4,4,4,5,5},{4,4,4,4,4,4,5,6},{4,4,4,4,4,4,5,7},{4,4,4,4,4,5,5,5},{4,4,4,4,4,5,5,6},{4,4,4,4,4,5,6,6},{4,4,4,4,5,5,5,5},{4,4,4,4,5,5,5,6},{4,4,4,5,5,5,5,5},{4,4,4,5,5,5,5,6},{4,4,5,5,5,5,5,5},{4,5,5,5,5,5,5,5}};
vector<array<int,8>> perms;
using P=array<int,8>;
P complement(P a){reverse(a.begin(),a.end());for(int &x:a)x=8-x;return a;}
struct Search{
 P a,b; int rows[8],cur[8]={},basis[8]={};
 uint64_t nodes=0,leaves=0; bool hit=false;
 unordered_map<uint32_t,bool> cache[5];
 int sums[9][256]; 
 bool check(int *v,int k){
  uint32_t key=0; for(int z=0;z<k;z++)key=(key<<8)|v[z]; // selected rows sorted? distinct actual order stable; fine
  auto &C=cache[k];auto it=C.find(key);if(it!=C.end())return it->second;
  int q[4];copy(v,v+k,q); sort(q,q+k);
  bool ok=true;do{
   int total=0;
   for(int j=0;j<8;j++){
    int mask=0;for(int i=0;i<k;i++)mask|=((q[i]>>j)&1)<<i;
    total+=T[k][b[j]][mask];
   }
   if(total<19*840){ok=false;break;}
  }while(next_permutation(q,q+k));
  if(C.size()<2000000)C.emplace(key,ok);return ok;
 }
 bool filters(int d){
  int v[4];
  for(int i=0;i<d;i++){v[0]=rows[i];v[1]=rows[d];if(!check(v,2))return false;}
  for(int i=0;i<d;i++)for(int j=i+1;j<d;j++){v[0]=rows[i];v[1]=rows[j];v[2]=rows[d];if(!check(v,3))return false;}
  for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)for(int k=j+1;k<d;k++){v[0]=rows[i];v[1]=rows[j];v[2]=rows[k];v[3]=rows[d];if(!check(v,4))return false;}
  return true;
 }
 bool exact(){
  leaves++;
  int c[8]={};for(int j=0;j<8;j++)for(int i=0;i<8;i++)c[j]|=((rows[i]>>j)&1)<<i;
  for(auto &p:perms){int total=0;for(int j=0;j<8;j++){int w=0;for(int i=0;i<8;i++)w|=((c[j]>>p[i])&1)<<i;total+=cost[w];}if(total<19)return false;}
  #pragma omp critical
  {cerr<<"WITNESS ";for(int x:rows)cerr<<x<<" ";cerr<<endl;}
  return true;
 }
 void dfs(int d,int equal){
  if(hit)return;nodes++;if(d==8){hit=exact();return;}
  for(int mask=1;mask<255;mask++){
   if(wt[mask]!=a[d]||(d>0&&a[d]==a[d-1]&&rev[mask]<rev[rows[d-1]]))continue;
   int ne=equal;bool ok=true;
   for(int j=0;j<7;j++)if((equal>>j)&1){int x=(mask>>j)&1,y=(mask>>(j+1))&1;if(x>y){ok=false;break;}if(x<y)ne&=~(1<<j);}
   if(!ok)continue;
   for(int j=0;j<8;j++){int c=cur[j]+((mask>>j)&1);if(c>b[j]||c+7-d<b[j]){ok=false;break;}}
   if(!ok)continue;
   int x=mask,p=-1;for(int j=7;j>=0;j--)if((x>>j)&1){if(basis[j])x^=basis[j];else{p=j;break;}}
   if(p<0)continue;
   rows[d]=mask;if(!filters(d))continue;
   basis[p]=x;for(int j=0;j<8;j++)cur[j]+=((mask>>j)&1);
   dfs(d+1,ne);
   for(int j=0;j<8;j++)cur[j]-=((mask>>j)&1);basis[p]=0;
  }
 }
};
int main(){
 for(int w=0;w<256;w++){wt[w]=__builtin_popcount(w);int mx=0,s=0;for(int j=0;j<8;j++){s+=((w>>j)&1)?1:-1;mx=max(mx,s);rev[w]|=((w>>j)&1)<<(7-j);}cost[w]=wt[w]-mx;}
 for(int k=0;k<=8;k++)for(int r=0;r<=8;r++)for(int pre=0;pre<(1<<k);pre++){int cnt=0,s=0;for(int w=pre;w<256;w+=1<<k)if(wt[w]==r){cnt++;s+=cost[w];}T[k][r][pre]=cnt?840*s/cnt:0;}
 P p{0,1,2,3,4,5,6,7};do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
 vector<pair<P,P>> cases; for(P a:profiles)for(P b:profiles)if(accumulate(a.begin(),a.end(),0)==accumulate(b.begin(),b.end(),0)){
  auto t=make_pair(a,b);P ca=complement(a),cb=complement(b); if(t>make_pair(b,a))continue;cases.push_back(t);}
 cerr<<"cases "<<cases.size()<<endl;
 atomic<bool> found=false;atomic<uint64_t> nodes=0,leaves=0;atomic<int> done=0;
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<(int)cases.size();i++){
  if(found)continue;
  Search s;s.a=cases[i].first;s.b=cases[i].second;int eq=0;for(int j=0;j<7;j++)if(s.b[j]==s.b[j+1])eq|=1<<j;s.dfs(0,eq);
  if(s.hit)found=true;nodes+=s.nodes;leaves+=s.leaves;
  #pragma omp critical
  {cerr<<"done "<<++done<<" case "<<i<<" nodes "<<s.nodes<<" leaves "<<s.leaves<<" a ";for(auto x:s.a)cerr<<x;cerr<<" b ";for(auto x:s.b)cerr<<x;cerr<<endl;}
 }
 cerr<<"FINAL done "<<done<<" nodes "<<nodes<<" leaves "<<leaves<<" found "<<found<<endl;
}

```
