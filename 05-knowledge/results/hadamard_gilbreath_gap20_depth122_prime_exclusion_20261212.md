# Gap 20 already loses height seven at depth 122 through prime starts 10^35

For blocks of consecutive odd primes whose ordinary gaps are at most 20, the normalized absolute-difference apex at depth 122 is at most 6 whenever the first prime is at most 10^35. Here depth 0 is the raw half-gap row, so the window has **123 gaps and 124 sites**.

[Nemenyi's unbounded argument](https://github.com/eliottcassidy2000/math/blob/ef844302e58bd7d01e6a9e97d4a4ba5777301f66/05-knowledge/results/nemenyi_gilbreath_gap20_sharp_height_seven_drop_20261212.md) proves the next row, depth 123, is always at most 6. I replayed all three completeness branches of his anchor enumeration at depths 122 and 123 and retained all twelve height-seven vertices of the depth-122 residue bank. Branches one and two have no candidates; branch three gives twelve words. The argument here does not change the unbounded cutoff.

## The six real choices

Reflection pairs the words. In one orientation they have 121 common sites and span 1474. To complete a word, independently choose one site from `{526,550}` and one pair from `{(1080,1120),(1080,1128),(1084,1120)}`. The other orientation reflects every site around the common span. This is a literal 121+1+2 decomposition: the choices are local replacements, not shifts of later sites. It matches the following short bank code. For a completeness replay in the linked code, add an output of the literal word in the last histogram loop for d=122 and v=7; the generated set here is identical to that output.

```js
const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}
console.log(bank.sort().join("\n"));
```

## Exact exclusion

For each word and each prime p, a permitted start residue is one for which no marked site is divisible by p. This is necessary for prime starts greater than the largest sieve prime; starts at most 1009 are checked directly with consecutive primes, so equality to a sieve prime is not discarded. I joined the permitted classes through 83 using CRT, with the parity check at 2 included. The next test, at 89 on all twelve shapes, is another CRT lift, so the arithmetic skips rejected positions rather than visiting them. The remaining tests are ordinary divisibility checks ordered by the fraction of allowed residues in that word.

The 12 waves give **7,501,274,974** possible word/start pairs through the prime-83 wheel, **995,663,067** after 89, and 33 after the first 16 further tests (the same prime set on all shapes, in slightly different orders). No start passes the remaining tests through 1009. Counts are for paired records (word,start), not unique starts across the word bank. No assumption on independence, on a prime-tuple heuristic, or on intervening primes is needed for the exclusion. A simultaneous prime block, even without insisting on consecutiveness, would have passed every test.

Compile the following C++17 code at optimization level 3. Feed the sorted bank from above into the executable and pass `35 83 1009`.

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;
using U=__uint128_t;
string out(U x){string s; do{s.push_back(char('0'+x%10));x/=10;}while(x);reverse(s.begin(),s.end());return s;}
int main(int argc,char** argv){
 int expo=argc>1?stoi(argv[1]):33, cap=argc>2?stoi(argv[2]):83, maxp=argc>3?stoi(argv[3]):1009;U lim=1;while(expo--)lim*=10;
 vector<int> ps;for(int p=2;p<=maxp;p++){bool ok=true;for(int d:ps){if(d*d>p)break;if(p%d==0){ok=false;break;}}if(ok)ps.push_back(p);}
 vector<bool> prime(maxp+2101,true);prime[0]=prime[1]=false;for(int p=2;p*p<(int)prime.size();p++)if(prime[p])for(int j=p*p;j<(int)prime.size();j+=p)prime[j]=false;
 vector<int> orig;for(int i=2;i<(int)prime.size();i++)if(prime[i])orig.push_back(i);
 for(int j=1;orig[j]<=maxp;j++){
  vector<int> gaps;for(int i=j;i<j+123;i++)gaps.push_back((orig[i+1]-orig[i])/2);
  if(*max_element(gaps.begin(),gaps.end())>10)continue;
  while(gaps.size()>1){for(size_t i=0;i+1<gaps.size();i++)gaps[i]=abs(gaps[i]-gaps[i+1]);gaps.pop_back();}
  assert(gaps.front()<7);
 }
 string word;int n=0;vector<unsigned long long> tot;
 while(cin>>word){
  assert(word.size()==123);vector<int> offs={0},seq;
  for(char c:word){int g=c==':'?10:c-'0';assert(1<=g&&g<=10);offs.push_back(offs.back()+2*g);seq.push_back(g);}
  while(seq.size()>1){for(size_t i=0;i+1<seq.size();i++)seq[i]=abs(seq[i]-seq[i+1]);seq.pop_back();}assert(seq.front()==7);
  struct Mask{int p,allowed;vector<bool> ok;};vector<Mask> tail;vector<U> R{0};U M=1;
  for(int p:ps){
   vector<bool> ok(p,true);for(int x:offs)ok[(p-x%p)%p]=false;
   int good=count(ok.begin(),ok.end(),true);assert(good);
   if(p<=cap){
    vector<U> S;vector<int> A;for(int x=0;x<p;x++)if(ok[x])A.push_back(x);
    int inv=1;while((M%p)*inv%p!=1)inv++;
    S.reserve(R.size()*A.size());
    for(U r:R){int old=r%p;for(int a:A){int k=(a-old+p)*inv%p;U z=r+M*k;if(z<=lim)S.push_back(z);}}
    R=move(S);M*=p;
   }else tail.push_back({p,good,move(ok)});
  }
  sort(tail.begin(),tail.end(),[](const Mask& a,const Mask& b){if(a.allowed*b.p!=b.allowed*a.p)return a.allowed*b.p<b.allowed*a.p;return a.p<b.p;});
  vector<unsigned long long> hist(tail.size()+1);U first=lim+1;
  auto& t=tail[0];vector<int> A;for(int a=0;a<t.p;a++)if(t.ok[a])A.push_back(a);
  int inv=1;while((M%t.p)*inv%t.p!=1)inv++;
  const U jump=M*t.p;
  for(U r:R){
   U left=r;if(left<=(U)maxp)left+=M;
   if(left<=lim)hist[0]+=(lim-left)/M+1;
   int old=r%t.p;
   for(int a:A){
    int k=(a-old+t.p)*inv%t.p;
    U x=r+M*k;if(x<=(U)maxp)x+=jump;
    for(;x<=lim;x+=jump){
     ++hist[1];size_t i=1;
     for(;i<tail.size();i++){auto& t=tail[i];if(!t.ok[x%t.p])break;++hist[i+1];}
     if(i==tail.size())first=min(first,x);
    }
   }
  }
  cout<<++n<<" reps "<<R.size()<<" candidates "<<hist[0]<<" through";
  for(size_t i=0;i<tail.size()&&i<16;i++)cout<<" "<<tail[i].p<<":"<<hist[i+1];
  cout<<" survivors "<<hist.back()<<" first "<<(first<=lim?out(first):"none")<<endl;
 }
 assert(n==12);
}
```
