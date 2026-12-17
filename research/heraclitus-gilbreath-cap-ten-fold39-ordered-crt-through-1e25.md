# Cap-ten fold-39 run of 22 excluded through starts at 10^26

The finite consecutive-prime cap-ten result extends from [10^24](https://github.com/eliottcassidy2000/math/blob/cb524323c8c0b3c266902185b12387556bfbcc7f/research/gilbreath-fold39-cap-ten-trillion-billion-billion-sieve.md) to **10^26**. A constant-parity run at fold 39 of half-gaps still has length at most 21 if its first supporting prime is at most 10^26 and every supporting full gap is at most 10. The ceiling does not improve here for unrestricted caps or starts.

The [complete parity shape catalogue](https://github.com/eliottcassidy2000/math/blob/ca02729c83340fa2316625d1dd378fb0843365bb/research/gilbreath-cap-ten-uniform-fold39-sharp-admissible-parity-run-22.md) reduces this to 42 words of length 61 (62 marked prime sites). A different CRT enumeration puts low-hole primes early rather than using a fixed ascending primorial. In each shape, sort the odd primes through 101 by their number of allowed start residues, breaking ties by prime. At one level all nodes share modulus M. Its least positive representative r lifts to exactly one r+kM for each allowed hole mod the next prime, with 0≤k<p. Reject r+kM>X immediately: no further lift can decrease it. As soon as M>X, a leaf represents at most one start. Test that point on all unused primes through 997. The special branch below simply observes that if X−r<M then k=0 is the only lift in range. This is exact integer CRT; it does not assume independence of guards or a density approximation.

| Upper bound on start | Accepted internal lifts | Leaves after M>X | Surviving start/tape pairs after prime 997 |
|---:|---:|---:|---:|
| 10^21 | 471958 | 396458 | 0 |
| 10^22 | 1764233 | 926837 | 0 |
| 10^23 | 10099362 | 9261966 | 0 |
| 10^24 | 37486948 | 25785920 | 0 |
| 10^25 | 289936142 | 75600426 | 0 |
| 10^26 | 970338003 | 756002287 | 0 |

Through 10^25, the last needed sieve prime is still exactly 227. A separate run recorded the maximum first rejected prime, checking unused primes in ascending order after the ordered prefix (which uses only primes through 101). As a witness to sharpness of that sieve cutoff, the tape `2432333133534231515135432334335432345312435124324515312451543` at 8061720363623726675518129 passes every smaller prime's marked-site test, but its marked offset 240 gives 227 × 35514186623893069055147. This statement is about this pure divisibility screen; the 10^26 result uses all primes through 997.

The small-start check from the [first finite replay](https://github.com/eliottcassidy2000/math/blob/c4479baab812cd066ba9685a854276f3af92110d/research/gilbreath-fold39-cap-ten-extremizers-no-occurrence-below-1e21.md) is unchanged: the cap-ten barrier 997→1009 prevents any start at most 997 from escaping the bounded component, and the maximum in that range is only 30 primes. For a larger start a veto prime through 997 is strictly smaller than any marked number, so it proves genuine compositeness. No test of the unmarked sites is needed.

## Reproduce

Append `console.log(good.yes.map(x=>x.word).join("\\n"))` to the pinned shape replay; save the 42 lines in words.txt. The input in catalogue order, with a final newline, has SHA256 `c4f9cdd25331ab646aa43b0c744f1a4ba330f1215d616624a2ad4a7ff044a5f8`. Compile the following as `g++ -O3 sieve.cpp -o sieve` and run `./sieve 26 < words.txt`. The exponent inputs discussed here use 128-bit integers with ample margin. An independent BigInt DFS matched all three counts at 10^21.

```cpp
#include <bits/stdc++.h>
using namespace std; using U=__uint128_t;
struct Prime {int p,inv; vector<int> h; vector<uint8_t> seen;};
unsigned long long visited=0,leaves=0,passed=0;
vector<Prime> T; vector<U> M; int depth; U LIMIT=1; string word;
string out(U x){if(!x)return "0";string s;for(;x;x/=10)s+=char('0'+x%10);reverse(s.begin(),s.end());return s;}
void dfs(int i,U r){
 if(i==depth){
  leaves++;
  if(r>997){
   for(int j=i;j<(int)T.size();j++)if(T[j].seen[r%T[j].p])return;
   ++passed;cout<<"survivor "<<out(r)<<" "<<word<<endl;
  }
  return;
 }
 const Prime &q=T[i];int t=r%q.p;
 if(LIMIT-r < M[i]){if(!q.seen[t]){++visited;dfs(i+1,r);}return;}
 for(int h:q.h){
  int k=(h-t+q.p)*q.inv%q.p;
  U s=r+k*M[i];
  if(s<=LIMIT){++visited;dfs(i+1,s);}
 }
}
int main(int argc,char**argv){
 for(int i=0;i<atoi(argv[1]);i++)LIMIT*=10;
 vector<int>P;for(int i=3;i<=997;i+=2){bool yes=1;for(int p:P){if(p*p>i)break;if(i%p==0){yes=0;break;}}if(yes)P.push_back(i);}
 int k=0;
 while(cin>>word){
  T.clear();vector<int>A(1,0);for(char c:word)A.push_back(A.back()+2*(c-'0'));
  for(int p:P){
   Prime q{p,1,{},vector<uint8_t>(p)};
   for(int x:A)q.seen[(p-x%p)%p]=1;
   for(int j=0;j<p;j++)if(!q.seen[j])q.h.push_back(j);
   T.push_back(q);
  }
  stable_sort(T.begin(),find_if(T.begin(),T.end(),[](const Prime&q){return q.p>101;}),[](const Prime&a,const Prime&b){
   return a.h.size()!=b.h.size()?a.h.size()<b.h.size():a.p<b.p;
  });
  M.assign(1,2);depth=0;
  while(M.back()<=LIMIT){
   Prime&q=T[depth++];int d=M.back()%q.p;
   while(q.inv*d%q.p!=1)q.inv++;
   M.push_back(M.back()*q.p);
  }
  dfs(0,1);
  if(++k%7==0)cerr<<"tapes "<<k<<" visited "<<visited<<" leaves "<<leaves<<" passed "<<passed<<endl;
 }
 cout<<out(LIMIT)<<" "<<visited<<" "<<leaves<<" "<<passed<<endl;
}
```
