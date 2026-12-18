#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
int main(int argc,char**argv){
 int n=512;
 const int N=1969000, anchor=1965289;
 vector<unsigned char> sieve(N+1);
 vector<int> p;
 for(int j=2;j<=N;j++)if(!sieve[j]){
  if(j>2)p.push_back(j);
  if(1LL*j*j<=N)for(int u=j*j;u<=N;u+=j)sieve[u]=1;
 }
 int a=find(p.begin(),p.end(),anchor)-p.begin();assert(a+101<(int)p.size());
 vector<int> old(n), tmp(80);
 for(int j=1;j<=a;j++){
  tmp[0]=(p[j]-p[j-1])/2;
  for(int s=1;s<min(j,80);s++)tmp[s]=abs(tmp[s-1]-old[s-1]);
  copy(tmp.begin(),tmp.end(),old.begin());
 }
 vector<int> par(n);
 for(int j=0;j<n;j++)par[j]=((p[a-j]-p[a-j-1])/2)&1;
 for(int b=1;b<n;b*=2)for(int j=0;j<n;j++)if(j&b)par[j]^=par[j^b];
 for(int j=0;j<n;j++)if(j>=80)old[j]=par[j];else assert((old[j]&1)==par[j]);
 vector<int> L(64,-1);int hot=-1;
 for(int j=0;j<n;j++)for(int h=2;h<=old[j];h++)L[h]=j;
 assert(L[2]==77);
 vector<vector<int>> D(n);
 for(int j=0;j<n;j++)for(int v=old[j]%2;v<=20;v+=2){
  bool ok=true;
  for(int h=2;h<(int)L.size();h++){
   if((j==L[h]&&v<h)||(j>L[h]&&v>=h))ok=false;
  }
  if(ok)D[j].push_back(v);
 }
 vector<int> gap(100),pr(101);
 for(int j=0;j<101;j++)pr[j]=p[a+j];
 for(int j=0;j<100;j++)gap[j]=(pr[j+1]-pr[j])/2;
 assert(*max_element(gap.begin(),gap.end())<64);
 for(int j=0;j<n;j++)if(D[j].back()>1)hot=j;

 int w=atoi(argv[1]),K=atoi(argv[2]),k=K-w+1;
 assert(w<=7&&*max_element(gap.begin(),gap.begin()+K)<36);
 for(int a=3;a+1<argc;a+=2){int d=atoi(argv[a]), v=atoi(argv[a+1]);assert(find(D[d].begin(),D[d].end(),v)!=D[d].end());D[d]={v};}
 constexpr unsigned R=18;
 unsigned powr[9]={1};for(int i=1;i<=w;i++)powr[i]=R*powr[i-1];
 unsigned sm=powr[w-1];
 vector<vector<unsigned>> V(k),W(k);
 vector<uint32_t> join(sm);
 vector<uint64_t> seen((powr[w]+63)>>6);
 vector<int> ref(gap.begin(),gap.begin()+K),next(K),pbit(K);
 auto bit=[&](int a){return (seen[a>>6]>>(a&63))&1;};
 auto set=[&](int a){seen[a>>6]|=uint64_t(1)<<(a&63);};
 auto un=[&](int a){seen[a>>6]&=~(uint64_t(1)<<(a&63));};
 for(int j=0;j<k;j++){unsigned a=0;for(int z=0;z<w;z++)a+=(gap[j+z]>>1)*powr[z];V[j].push_back(a);}
 vector<int> ever(K);
 size_t peak=1;int ans=K;ofstream fd("/tmp/gilDom.txt");
 for(int d=0;d<n;d++){
   bool cold=d>hot; vector<uint64_t> domains(K);
   for(int t=0;t<K;t++){pbit[t]=ref[t]&1;next[t]=abs(ref[t]-(t?ref[t-1]:old[d]));}
   for(int j=0;j<k;j++){
    // Only the terminal projection matters for candidate appends; binary tail checked for all.
    for(unsigned a:V[j]){for(int z=0;z<w;z++){int x=2*(a%R)+pbit[j+z];a/=R;domains[j+z]|=1ull<<x;if(x>1)cold=false;if(x!=ref[j+z])ever[j+z]=1;}}
   }
   fd<<d;for(int t=0;t<K;t++)fd<<" "<<domains[t];fd<<"\n"; if(domains.back()!=(1ull<<ref.back()))cerr<<"target "<<d<<" "<<domains.back()<<" true "<<ref.back()<<"\n";if(cold){cout<<"depth "<<d<<" peak "<<peak<<" exact clocks:";for(int j=0;j<K;j++)if(!ever[j])cout<<" "<<j+1;cout<<"\n";return 0;}
   for(int j=0;j<k;j++){
    auto &C=W[j]; C.clear();
    auto insert=[&](unsigned b){if(!bit(b)){set(b);C.push_back(b);}};
    if(j)for(unsigned a:V[j-1])join[a/R]|=1u<<(a%R);
    for(unsigned a:V[j]){
      const unsigned pred=j?join[a%sm]:0;if(j&&!pred)continue;
      unsigned q=a,x=2*(q%R)+pbit[j],b=0;
      for(int z=1;z<w;z++){q/=R;unsigned y=2*(q%R)+pbit[j+z];b+=(abs(int(y)-int(x))>>1)*powr[z];x=y;}
      int first=2*(a%R)+pbit[j];
      if(!j){for(int x:D[d])insert(b+(abs(first-x)>>1));}
      else {for(auto f=pred;f;f&=f-1)insert(b+(abs(first-(2*int(__builtin_ctz(f))+pbit[j-1]))>>1));}
    }
    if(j)for(unsigned a:V[j-1])join[a/R]=0;
    for(unsigned a:C)un(a);
    peak=max(peak,C.size());if(C.empty())return 2;
    if(peak>22000000){cout<<"cap "<<d<<" "<<j<<" peak "<<peak<<"\n";return 0;}
   }
   for(int j=1;j<k;j++){
    for(unsigned a:W[j-1])set(a/R);
    auto &P=W[j];P.erase(remove_if(P.begin(),P.end(),[&](unsigned a){return !bit(a%sm);}),P.end());
    for(unsigned a:W[j-1])un(a/R);
   }
   for(int j=k-2;j>=0;j--){
    for(unsigned a:W[j+1])set(a%sm);
    auto &P=W[j];P.erase(remove_if(P.begin(),P.end(),[&](unsigned a){return !bit(a/R);}),P.end());
    for(unsigned a:W[j+1])un(a%sm);
   }
   swap(V,W);swap(ref,next);
   if(d%10==0)cerr<<d<<" "<<peak<<"\n";
 }
 cout<<"uncertified\n";
}

