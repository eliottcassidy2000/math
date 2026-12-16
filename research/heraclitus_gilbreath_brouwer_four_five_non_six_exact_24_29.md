# Four non-six insertions cost exactly 24 deletions; five cost 29

Fix [Brouwer's 166 weight-six rows](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H). An outside mask is compatible with another when both directed differences have size at least two. The cost of a compatible inserted collection is the size of its **joint** conflict union among the original rows.

- Four inserted non-six rows first fit at **24 deletions**. There are exactly **five** attaining fours, all weight seven.
- Five inserted non-six rows first fit at **29 deletions**. There are exactly **34** attaining fives, all weight seven; no six non-six rows fit at this budget.
- No weight-five row accompanies three other non-six rows until **27 deletions**. At that budget there are sixteen fours of weights (5,7,7,7), and one of weights (5,5,7,7), aside from 7,524 all-seven fours. No other non-six weights occur in fours through 29.

This refines the composition of exchanges; it does not assert the general maximum bank size when new weight-six rows are also allowed. [Shannon's preceding exact three-row threshold](https://github.com/eliottcassidy2000/math/blob/efa726a6996f033d3f076e94cf41f8c0db377fc6/research/gilbreath-thirteen-wheel-non-six-insertion-frontier-through-twenty.md) is 19. [Nemenyi's total-size plateau](https://github.com/eliottcassidy2000/math/blob/00ae4404d88c8eb9059dc4a0c2e32050f196265b/research/gilbreath-thirteen-wheel-three-nonsix-plateau-through-25.md) permits extra rows at every weight and remains a separate optimization. None of these is a prime-gap result.

## Exact census and witnesses

| Exact deletion count | Four non-six | Five non-six |
|---:|---:|---:|
| ≤23 | 0 | 0 |
| 24 | 5 | 0 |
| 25 | 93 | 0 |
| 26 | 1,020 | 0 |
| 27 | 7,541 | 0 |
| 28 | 46,043 | 0 |
| 29 | 238,702 | 34 |

The five four-row minimum collections, in decimal mask notation:
```
6938 6716 6478 4414
7016 6938 6716 6516
7080 6716 6388 2492
7080 6938 6858 6716
7080 6938 6858 6733
```
A five-row minimum witness is `6764 6430 6388 4924 4572`. Three of the five four-row minima contain a cost-19 triple; the other two do not. So extending only the minimum triples does not give the complete next layer.

## Replay

An inserted row is a vertex carrying a bit mask of its original conflicts. Delete any candidate of individual cost above 29. A compatible final family must be a clique in the graph cut by pair-union cost ≤29, but clique membership alone is not enough. The recursion below uses bitset intersections to generate each descending clique once, and tests its running conflict union as one mask. Its depth-six census is exhaustive up to cost 29. The triple counts already reproduce the published 19–26 comparison rows. An independent JS replay reproduced the five depth-four minima with cap 24.

The program takes **decimal masks** from stdin. Convert the hexadecimal blocks in Brouwer's linked data file into decimal first, e.g. run this command before feeding the results to the C++ program:
```python
import re, sys
s = ''.join(x.strip() for x in sys.stdin if re.fullmatch('[0-9a-fA-F]+', x.strip()))
print(*(int(s[i:i+4], 16) for i in range(0, len(s), 4)))
```

Compile with C++17 and optimization, run with arguments `29 6`:
```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct M {U x=0,y=0,z=0;};
M operator|(M a,M b){return {a.x|b.x,a.y|b.y,a.z|b.z};}
int cost(M a){return __builtin_popcountll(a.x)+__builtin_popcountll(a.y)+__builtin_popcountll(a.z);}
int wt(int n){return __builtin_popcount((unsigned)n);}
bool ok(int a,int b){return wt(a&~b)>=2&&wt(b&~a)>=2;}
int main(int argc,char**argv){
 int cap=argc>1?atoi(argv[1]):26,mmax=argc>2?atoi(argv[2]):6;
 vector<int>A; for(int x;cin>>x;) A.push_back(x);
 if(A.size()!=166||set<int>(A.begin(),A.end()).size()!=166)return 2;
 for(int i:A)for(int j:A)if(wt(i)!=6||(i!=j&&!ok(i,j)))return 3;
 vector<int>L;vector<M>D;
 for(int x=0;x<8192;x++)if(wt(x)!=6){
  M z;for(int i=0;i<166;i++)if(!ok(x,A[i])){
   if(i<64)z.x|=1ull<<i;
   else if(i<128)z.y|=1ull<<(i-64);
   else z.z|=1ull<<(i-128);
  }if(cost(z)<=cap){L.push_back(x);D.push_back(z);}
 }
 int n=L.size(),nw=(n+63)/64;
 vector<vector<U>> G(n,vector<U>(nw)); long long edges=0;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(ok(L[i],L[j])&&cost(D[i]|D[j])<=cap){G[i][j/64]|=1ull<<(j%64);edges++;}
 vector<vector<long long>> count(mmax+1,vector<long long>(cap+1));
 vector<vector<vector<int>>> witness(mmax+1,vector<vector<int>>(cap+1));
 vector<vector<map<vector<int>,long long>>> types(mmax+1,vector<map<vector<int>,long long>>(cap+1));
 vector<int> X; vector<vector<U>> S(mmax+1,vector<U>(nw));
 function<void(int,int,M,int)> dfs=[&](int d,int i,M a,int h){
   if(d>=3){
    count[d][h]++;if(witness[d][h].empty())witness[d][h]=X;
    vector<int>W;for(int x:X)W.push_back(wt(x));sort(W.begin(),W.end());types[d][h][W]++;
   }
   if(d==mmax)return;
   for(int b=0;b<=i/64;b++)for(U v=S[d][b];v;v&=v-1){
    int j=64*b+__builtin_ctzll(v);M t=a|D[j];int q=cost(t);if(q>cap)continue;
    if(d+1<mmax)for(int k=0;k<=j/64;k++)S[d+1][k]=S[d][k]&G[j][k];
    X.push_back(L[j]);dfs(d+1,j,t,q);X.pop_back();
   }
 };
 for(int i=0;i<n;i++){X={L[i]};for(int b=0;b<=i/64;b++)S[1][b]=G[i][b];dfs(1,i,D[i],cost(D[i]));}
 cout<<"cap "<<cap<<" vertices "<<n<<" edges "<<edges<<'\n';
 for(int d=3;d<=mmax;d++)for(int h=0;h<=cap;h++)if(count[d][h]){
  cout<<d<<' '<<h<<' '<<count[d][h]<<" : ";for(int x:witness[d][h])cout<<x<<' ';cout<<" : ";
  for(auto &z:types[d][h]){for(int x:z.first)cout<<x;cout<<'='<<z.second<<' ';}cout<<'\n';
 }
}
```
