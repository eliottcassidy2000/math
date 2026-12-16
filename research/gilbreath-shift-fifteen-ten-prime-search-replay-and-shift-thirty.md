# Reproducing the partial-wheel search and the next shift

The [three certified ten-prime packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) do not depend on this search code. It records the discovery procedure, with exact CRT arithmetic and a probable-prime first pass. Final primality is established separately by the published Lucas replay.

## Next admissible eleven-endpoint shift

For positive half-gap shift a, the next eleven proposed physical endpoint offsets are
```
[0,0,4,18,34,34,70,70,70,70,70][j] + 2ja,   j=0,...,10.
```
Modulo 3 or 5 the residues do not cover the full prime exactly when a is zero modulo that prime. Modulo 7 the only forbidden shift is a=1. All shifts pass modulo 11, and larger primes have more positions than the eleven marks; parity already passes. Thus the admissible positive shifts have a≡0 (mod 15), a not congruent to 1 (mod 7), and the least one is **30**. The new offsets are 0,60,124,198,274,334,430,490,550,610,670. This proves local admissibility, not an actual eleven-prime realization. The ten-prime certificates already prove that shift 15 stops sharply one mark earlier.

```js
const T=[0,0,4,18,34,34,70,70,70,70,70];
const good=p=>Array.from({length:p},(_,i)=>i).filter(a=>new Set(T.map((t,j)=>(t+2*j*a)%p)).size<p);
if(good(3).join()!=="0"||good(5).join()!=="0"||good(7).join()!=="0,2,3,4,5,6"||good(11).length!==11)throw Error("wrong shift list");
```

## Beam and exact progression sieve

Save the two snippets separately and compile with GCC or Clang supporting 128-bit integers. The second also needs GMP and OpenMP. The beam orders by the number of unresolved named offsets, then a deterministic tie score; only the first numerical residue retained for each unresolved mask is used. This is a search heuristic, not a census. To reproduce a single discovered start without rescanning, the certificate note gives its stride, residue and index.

Typical commands are:
```sh
g++ -O3 -std=c++17 beam.cpp -o beam
g++ -O3 -std=c++17 -fopenmp search.cpp -lgmp -o search
./beam 59 45000 > beam59.txt
./beam 67 60000 > beam67.txt
./beam 73 60000 > beam73.txt
./search beam59.txt 200000 45000 2011 0
./search beam67.txt 350000 42000 2011 0
./search beam73.txt 420000 42000 2011 0
```
Arguments to beam are cap and width. Arguments to search are class file, number of indices, row count, small-prime cutoff, and lower progression index. GMP's test is used only to return candidates for exact proof. Stop-on-first and thread scheduling can change which candidate prints first.

### beam.cpp

```cpp
#include <bits/stdc++.h>
using namespace std; using U=uint64_t;using Big=__uint128_t;
const vector<int>E={0,15,32,54,77,92,125,140,155,170};
struct B{U a=0,b=0,c=0; bool operator==(const B& x)const{return a==x.a&&b==x.b&&c==x.c;}};
struct H{size_t operator()(const B&x)const{return x.a*0x9e3779b97f4a7c15ull+x.b*0xbf58476d1ce4e5b9ull+x.c*0x94d049bb133111ebull;}};
void bit(B&b,int z){if(z<64)b.a|=1ull<<z;else if(z<128)b.b|=1ull<<(z-64);else b.c|=1ull<<(z-128);}
B removeMask(B a,B b){return {a.a&~b.a,a.b&~b.b,a.c&~b.c};}
int pop(B x){return __builtin_popcountll(x.a)+__builtin_popcountll(x.b)+__builtin_popcountll(x.c);}
struct Row{B Uc;Big residue; U hash;};
string str(Big a){if(!a)return "0";string s;while(a){s.push_back('0'+int(a%10));a/=10;}reverse(s.begin(),s.end());return s;}
int mod(long long x,int p){return (x%p+p)%p;}
int main(int argc,char**argv){
 int maxp=argc>1?atoi(argv[1]):71,K=argc>2?atoi(argv[2]):12000;
 vector<int>Ps;for(int p=3;p<=maxp;p+=2){bool b=true;for(int k=2;k*k<=p;k++)if(p%k==0)b=false;if(b)Ps.push_back(p);}
 vector<pair<int,B>> O[40]; B J{};
 for(int x=1;x<170;x++)if(!binary_search(E.begin(),E.end(),x))bit(J,x);
 for(int i=0;i<(int)Ps.size();i++){int p=Ps[i];for(int r=0;r<p;r++){
  if(any_of(E.begin(),E.end(),[&](int e){return e%p==r;}))continue;
  B b{};for(int x=r;x<170;x+=p)if(x>0)bit(b,x);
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

### search.cpp

```cpp
#include <bits/stdc++.h>
#include <gmp.h>
#include <omp.h>
using namespace std;using U=uint64_t;using WIDE=__uint128_t;
const array<int,10>E={0,30,64,108,154,184,250,280,310,340};
WIDE p128(const string&s){WIDE x=0;for(auto c:s)x=x*10+c-'0';return x;}
string s128(WIDE x){if(!x)return "0";string s;while(x){s.push_back('0'+int(x%10));x/=10;}reverse(s.begin(),s.end());return s;}
void set128(mpz_t x,WIDE n){U a[2]={U(n),U(n>>64)};mpz_import(x,2,-1,8,0,0,a);}
bool sp(int a){if(a<2)return false;for(int k=2;k*k<=a;k++)if(a%k==0)return false;return true;}
struct Sieve{int p,re;vector<int> shifts;};
int main(int argc,char**argv){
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
   vector<int>Q;for(int e=2;e<340;e+=2)if(!binary_search(E.begin(),E.end(),e)&&prime(n+e))Q.push_back(e);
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
