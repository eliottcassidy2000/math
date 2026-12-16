# Shift 30: initial eleven-endpoint partial-wheel screen

This is a forward search after the [three certified ten-prime packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md). Half-offset shift 30 permits 11 and 12 prescribed endpoints locally; the present outcome does **not** realize either consecutive-prime packet.

- Cap 67: ranked a beam of width 45,000, kept 35,000 physical starts, and tested 250,000 indices each, **8,750,000,000** starts on distinct progressions. Exactly **15,935,244** passed the endpoint sieve through 2011. None passed all eleven probable-prime tests. The wheel stride is 7,858,321,551,080,267,055,879,090 and the best beam coverage left 51 named odd interior sites.
- The shorter cap-59 screen produced an eleven-endpoint *near miss* at 39838894655667328072908379. Ten unmarked physical offsets also pass probable primality: 64,190,322,382,472,484,570,588,624,648. That is a search lead only, not an exact primality certificate or an admissible consecutive packet. The cap-59 run has now completed all 40,000 × 260,000 = **10,400,000,000** starts; exactly **14,079,160** passed its small-prime endpoint sieve and the start above was the only one passing all eleven probable-prime tests. The cap-73 search was still running at this checkpoint.

Build the two snippets below with GCC/Clang and GMP as in the [shift-15 source](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md). The final argument 11 or 12 chooses the number of protected endpoints. The search is bounded to use 128-bit start/stride arithmetic; do not take a wheel so large that its modulus times the index overflows.

```sh
g++ -O3 -std=c++17 beam.cpp -o beam
g++ -O3 -std=c++17 -fopenmp search.cpp -lgmp -o search
./beam 67 45000 11 > beam67.txt
./search beam67.txt 250000 35000 2011 0 11
./beam 59 70000 11 > beam59.txt
./search beam59.txt 260000 40000 2003 0 11
./beam 73 65000 11 > beam73.txt
./search beam73.txt 320000 38000 4001 0 11
```

This run ranks by unresolved set size then one hash; it does not enumerate all possible physical starts and can merge histories with the same unresolved set. The [exact frontier](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md) keeps those histories, the [survivor-hazard reversal](https://github.com/eliottcassidy2000/math/blob/0098951feaef834614ad76cc1493d296eb8957e1/research/gilbreath-shift-thirty-wheel-survivor-hazard-reversals.md) keeps which addresses survive, and the [optional-prime conflict hypergraph](https://github.com/eliottcassidy2000/math/blob/71d0cc6dc6a5b8fab355edbaf55bc6b29b3dce8b/research/ramanujan-gilbreath-optional-prime-conflict-hypergraph.md) keeps their dependence. They price different aspects of a better next search.

## beam.cpp
```cpp

#include <bits/stdc++.h>
using namespace std; using U=uint64_t;using Big=__uint128_t;
vector<int>E={0,30,62,99,137,167,215,245,275,305,335,365}; int endpos=365;
struct B{array<U,6>A{}; bool operator==(const B& x)const{return A==x.A;}};
struct H{size_t operator()(const B&x)const{U h=0;for(auto z:x.A)h=(h^z)*0xbf58476d1ce4e5b9ull;return h;}};
void bit(B&b,int z){b.A[z/64]|=1ull<<(z%64);}
B removeMask(B a,B b){for(int i=0;i<6;i++)a.A[i]&=~b.A[i];return a;}
int pop(B x){int t=0;for(auto z:x.A)t+=__builtin_popcountll(z);return t;}
struct Row{B Uc;Big residue; U hash;};
string str(Big a){if(!a)return "0";string s;while(a){s.push_back('0'+int(a%10));a/=10;}reverse(s.begin(),s.end());return s;}
int mod(long long x,int p){return (x%p+p)%p;}
int main(int argc,char**argv){
 int maxp=argc>1?atoi(argv[1]):71,K=argc>2?atoi(argv[2]):12000;
 if(argc>3&&atoi(argv[3])==11){E.pop_back();endpos=E.back();}
 vector<int>Ps;for(int p=3;p<=maxp;p+=2){bool b=true;for(int k=2;k*k<=p;k++)if(p%k==0)b=false;if(b)Ps.push_back(p);}
 vector<pair<int,B>> O[40]; B J{};
 for(int x=1;x<endpos;x++)if(!binary_search(E.begin(),E.end(),x))bit(J,x);
 for(int i=0;i<(int)Ps.size();i++){int p=Ps[i];for(int r=0;r<p;r++){
  if(any_of(E.begin(),E.end(),[&](int e){return e%p==r;}))continue;
  B b{};for(int x=r;x<endpos;x+=p)if(x>0)bit(b,x);
  O[i].push_back({r,b});
 }}
 Big M=2;vector<Row>V{{J,1,0}},N;
 for(int j=0;j<(int)Ps.size();j++){
  const int p=Ps[j],Mm=M%p;int inv=1;while((inv*Mm)%p!=1)inv++;
  N.clear();for(auto v:V)for(auto [r,b]:O[j]){
    B x=removeMask(v.Uc,b);Big z=v.residue+M*mod(inv*mod(-2*r-int(v.residue%p),p),p);
    U a=v.hash*0x89da49d2c2983931ull+r*0xa3c183fc2e039a3full+p*0xead739638415ad01ull;
    a^=a>>29;a*=0xc81df6cf5b3a5f25ull;a^=a>>31;
    N.push_back({x,z,a});
  }
  int w=j+1;
  vector<int> S(N.size());for(int i=0;i<(int)N.size();i++)S[i]=pop(N[i].Uc);
  vector<int>I(N.size());iota(I.begin(),I.end(),0);
  auto cmp=[&](int a,int b){return S[a]!=S[b]?S[a]<S[b]:N[a].hash<N[b].hash;};
  if((int)I.size()>K*5){nth_element(I.begin(),I.begin()+K*5,I.end(),cmp);I.resize(K*5);}
  sort(I.begin(),I.end(),cmp);V.clear();unordered_set<B,H> seen;
  for(int i:I){if(seen.insert(N[i].Uc).second)V.push_back(N[i]);if((int)V.size()>=K)break;}
  M*=p;
  cerr<<"p="<<p<<" modulus "<<str(M)<<" beam "<<V.size()<<" minleft "<<pop(V[0].Uc)<<" maxleft "<<pop(V.back().Uc)<<endl;
 }
 cout<<str(M)<<"\n";for(auto x:V)cout<<str(x.residue)<<" "<<pop(x.Uc)<<"\n";
}


```

## search.cpp
```cpp

#include <bits/stdc++.h>
#include <gmp.h>
#include <omp.h>
using namespace std;using U=uint64_t;using WIDE=__uint128_t;
vector<int>E={0,60,124,198,274,334,430,490,550,610,670,730};
WIDE p128(const string&s){WIDE x=0;for(auto c:s)x=x*10+c-'0';return x;}
string s128(WIDE x){if(!x)return "0";string s;while(x){s.push_back('0'+int(x%10));x/=10;}reverse(s.begin(),s.end());return s;}
void set128(mpz_t x,WIDE n){U a[2]={U(n),U(n>>64)};mpz_import(x,2,-1,8,0,0,a);}
bool sp(int a){if(a<2)return false;for(int k=2;k*k<=a;k++)if(a%k==0)return false;return true;}
struct Sieve{int p,re;vector<int> shifts;};
int main(int argc,char**argv){
 if(argc>6&&atoi(argv[6])==11)E.pop_back();
 ifstream in(argv[1]);int K=stoi(argv[2]), rowmax=stoi(argv[3]), bound=stoi(argv[4]), low=stoi(argv[5]);
 string w; in>>w; WIDE W=p128(w);vector<pair<WIDE,int>>A;
 for(string s;int(A.size())<rowmax && in>>s;){int m;in>>m;A.push_back({p128(s),m});}
 vector<Sieve>D;for(int p=2;p<=bound;p++)if(W%p&&sp(p)){
  int a=int(W%p),i=1;while(a*i%p!=1)i++;
  vector<int>v;for(int e:E)v.push_back((p-int(U(i)*e%p))%p);
  sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());D.push_back({p,i,v});
 }
 U passed=0,tuples=0;int rows=0;bool found=false;
 cerr<<"rows "<<A.size()<<" stride "<<s128(W)<<" width "<<K<<" sieve "<<D.size()<<endl;
 #pragma omp parallel
 {
 mpz_t zz;mpz_init(zz);
 auto prime=[&](WIDE n){set128(zz,n);return mpz_probab_prime_p(zz,1)>0;};
 #pragma omp for schedule(dynamic,4) reduction(+:passed,tuples)
 for(int r=0;r<(int)A.size();r++){
  if(__atomic_load_n(&found,__ATOMIC_RELAXED))continue;
  WIDE s=A[r].first+W*U(low);vector<uint8_t>B(K);
  for(auto&d:D){
   int t=(d.p-U(s%d.p)*d.re%d.p)%d.p;
   for(int h:d.shifts){int i=t+h;if(i>=d.p)i-=d.p;for(;i<K;i+=d.p)B[i]=1;}
  }
  for(int k=0;k<K;k++)if(!B[k]){
   WIDE n=s+W*U(k);if(n<=bound)continue;passed++;
   bool live=true;for(int e:E)if(!prime(n+e)){live=false;break;}if(!live)continue;tuples++;
   vector<int>Q;for(int e=2;e<E.back();e+=2)if(!binary_search(E.begin(),E.end(),e)&&prime(n+e))Q.push_back(e);
   #pragma omp critical
   {
    if(Q.empty()){cout<<"FOUND "<<s128(n)<<" "<<r<<" "<<k+low<<endl;__atomic_store_n(&found,true,__ATOMIC_RELAXED);}
    else{cout<<"near "<<s128(n)<<" "<<Q.size()<<":";for(int e:Q)cout<<" "<<e;cout<<endl;}
   }
   if(Q.empty())break;
  }
  #pragma omp critical
  {if(++rows%2000==0)cerr<<"rows done "<<rows<<endl;}
 }
 mpz_clear(zz);
 }
 cout<<"END "<<rows<<" "<<passed<<" "<<tuples<<" "<<found<<endl;
}


```
