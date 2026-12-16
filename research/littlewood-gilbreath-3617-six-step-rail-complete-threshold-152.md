# Exact six-step deletion-rail repair costs at every length at 3617

On the cyclic six-step rail for the original **equal-ratio** width-eight wheel, the exact number of foreign tiles needed to repair the deleted sites R_k={6,12,…,6k} mod 452 is

| k | Exact cost |
|---|---:|
| 1–108 | 2k+1 |
| 109–151 | 2k |
| 152–225 | 2k−1 |

The new threshold is **152**, not 171. In particular 151 deletions need 302 replacements and 152 deletions need 303. This uses [the first-saving certificate and the 2k construction](https://github.com/eliottcassidy2000/math/blob/b14cf792e80c3a881a5f410afdf7a6b70b5ae273/research/gilbreath-3617-cyclic-six-rail-first-saving-109.md), and sharpens the [explicit 171–225 construction](https://github.com/eliottcassidy2000/math/blob/e5c6eda03e623b98a10de5a66fd84a117c7c68fc/research/gilbreath-3617-exact-six-step-repair-171-through-225.md). This has no bearing on the already known uniqueness of the 451-arm minimum under this prefix.

## Why the satisfiability check is exact

Lanes 0 and 7 on the even rail give 2k−1 separately chargeable demands: all k lane-0 sites and k−1 lane-7 sites (the fixed prefix already supplies the lane-7 site at 6). All foreign tiles have an odd displacement between these lanes, so no tile can meet two charged demands. To attain the bound, choose exactly one foreign tile for each of those demands. Each gives seven choices, one per foreign type. Use a Boolean variable for a tile, one positive clause and pairwise exclusions per demand, and a positive clause containing **all available tiles** for each unfilled target in the remaining six lanes. Because the seven-option sets of different demands are disjoint, this is equivalent to filling every unprotected address with precisely 2k−1 tiles. The input formula does not restrict the changed sites or assume that an older repair template is retained.

Two different solvers agreed on all 92 cases from 134 through 225. The 18 negative cases (134–151) were also verified independently by reverse unit propagation, using 30,767 additions in total including the final contradictions. All 74 positive cases were checked by enumerating the actual contacts. Earlier costs and upper bounds through 151 are the ones in the linked first-saving certificate. No numerical feasibility threshold enters the proof.

For a compact positive witness at 152, read the digits below in increasing rung order, taking lane 0 then lane 7 at each rung and skipping lane 7 at 6. Each digit gives a zero-based index in the seven foreign types, as in the replay.

```text
333615050135040501360606060626060606060606060606060606033606060606060636051526060606360215161216121515161216121612161216121515161216121612151515161216141415151415141515151615161516151615161515151215161516151515151615151515151515151515160606160616061606160616060606060616061606060606160606050536060606060
```

## Exact replay

Save the C++ verifier as rail-rup.cpp, compile with `g++ -O3 -std=c++17 rail-rup.cpp -o rail-rup`, and run the Python block with python-sat installed. The replay checks every negative proof with unit propagation rather than trusting the solver's no answer. It verifies each positive witness by direct integer incidence. Keeping clauses that the solver deletes is harmless for RUP: it strengthens every unit-propagation contradiction.

```python
from pysat.solvers import Glucose4
import json,sys,subprocess
N=452
E=sorted([0,18,1,36,2085,19,2055,54],key=lambda a:a%8)
S=[[(E[(j-i+7)%8]-e-E[7-i])//8%N for j,e in enumerate(E)] for i in range(7)]
F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]]
def formula(k):
    R=[6*x%N for x in range(1,k+1)]
    slots=[[1+i*N+(x-S[i][j])%N for i in range(7)] for x in R for j in (0,7) if x not in F[j]]
    V=set(sum(slots,[])); assert len(V)==7*(2*k-1)
    targets=[(j,x) for x in R for j in (1,2,3,4,5,6) if x not in F[j]]
    cov=[sorted(V&{1+i*N+(x-S[i][j])%N for i in range(7)}) for j,x in targets]
    return R,slots,V,slots+cov+[[-a,-b] for xs in slots for i,a in enumerate(xs) for b in xs[i+1:]]
def check_cover(k,W):
    R,slots,V,_=formula(k)
    assert len(W)==2*k-1 and set(W)<=V
    C={(j,(x%N+S[x//N][j])%N) for t in W for x in [t-1] for j in range(8)}
    assert all(x in F[j] or (j,x) in C for x in R for j in range(8))
def solve(k,check=False):
    R,slots,V,C=formula(k)
    with Glucose4(bootstrap_with=C,with_proof=True) as s:
        ok=s.solve()
        if ok:
            W=[v for v in s.get_model() if v>0]
            check_cover(k,W)
            return W,0
        proof=s.get_proof()
        if check:
            inp=str(len(C))+"\n"+"".join(" ".join(map(str,c))+" 0\n" for c in C)+"\n".join(proof)+"\n"
            a=subprocess.run(["./rail-rup"],input=inp,text=True,capture_output=True)
            assert a.returncode==0,(k,a.stderr)
            print("verified",k,int(a.stdout),file=sys.stderr)
        return None,len(proof)
if __name__=="__main__":
    boundary="333615050135040501360606060626060606060606060606060606033606060606060636051526060606360215161216121515161216121612161216121515161216121612151515161216141415151415141515151615161516151615161515151215161516151515151615151515151515151515160606160616061606160616060606060616061606060606160606050536060606060"
    slots=formula(152)[1]
    assert len(boundary)==len(slots)
    check_cover(152,[g[int(t)] for g,t in zip(slots,boundary)])
    for k in range(134,226):
        w,n=solve(k,True)
        assert (w is not None)==(k>=152)
        print(k,2*k-(w is not None),flush=True)

```

```cpp
#include <algorithm>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr int V=7*452;
struct Verifier {
 vector<vector<int>> cnf, occ[2]; vector<int> units, open;
 signed char mark[V+1]={};
 Verifier(){occ[0].resize(V+1);occ[1].resize(V+1);}
 void add(vector<int> c) {
  sort(c.begin(),c.end());c.erase(unique(c.begin(),c.end()),c.end());
  if(c.size()==1)units.push_back(c[0]);
  for(int x:c)occ[x<0][abs(x)].push_back(cnf.size());
  cnf.push_back(c);open.push_back(c.size());
 }
 bool rup(const vector<int>& c) {
  vector<int> todo,touched;
  auto val=[&](int x) { return x>0?mark[x]:-mark[-x]; };
  auto enq=[&](int x) {
   if(val(x)<0)return false;
   if(!val(x)){mark[abs(x)]=x>0?1:-1;todo.push_back(x);}
   return true;
  };
  bool ok=true;
  for(int x:units)if(ok)ok=enq(x);
  for(int x:c)if(ok)ok=enq(-x);
  for(unsigned i=0;i<todo.size()&&ok;i++){
   const int x=todo[i];
   for(int j:occ[x>0][abs(x)]){
    touched.push_back(j);
    if(!(--open[j])){ok=false;break;}
    if(open[j]==1){
     // A different enqueued assignment may already falsify the last literal.
     int q=0;for(int z:cnf[j])if(val(z)>=0){q=z;break;}
     if(!q||!enq(q)){ok=false;break;}
    }
   }
  }
  for(int j:touched)open[j]++;
  for(int x:todo)mark[abs(x)]=0;
  return !ok;
 }
};
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int n;cin>>n;string line;getline(cin,line);
 Verifier s;
 for(int i=0;i<n;i++){
   getline(cin,line);istringstream t(line);vector<int> c;int x;
   while(t>>x&&x)c.push_back(x);
   s.add(c);
 }
 int checked=0;
 while(getline(cin,line)){
   if(line.empty()||line[0]=='d')continue;
   istringstream t(line);vector<int> c;int x;
   while(t>>x&&x)c.push_back(x);
   if(!s.rup(c)){cerr<<"Invalid RUP at "<<checked<<"\n";return 1;}
   checked++;
   if(c.empty()){cout<<checked<<"\n";return 0;}
   s.add(c);
 }
 return 2;
}
```
