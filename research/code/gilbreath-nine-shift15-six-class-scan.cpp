#include <bits/stdc++.h>
#include <gmpxx.h>
#include <omp.h>
using namespace std;
const vector<int> off={0,30,64,108,154,184,250,280,310,340};
const mpz_class M("279734996817854936178276161872067809674997230");
int inv(int a,int p){int r=p-2,s=1;for(;r;r>>=1,a=(long long)a*a%p)if(r&1)s=(long long)s*a%p;return s;}
int main(int argc,char**argv){
 long long K=argc>1?stoll(argv[1]):1000000000; 
 int L=150000, B=262144;vector<int>P,G;vector<char>is(L+1,true);
 for(int p=2;p<=L;p++)if(is[p]){if(p<=109)G.push_back(p);else P.push_back(p);if((long long)p*p<=L)for(int j=p*p;j<=L;j+=p)is[j]=false;}
 set<mpz_class> uniq;
 uniq.insert(mpz_class("12724429213776792441006990903968853504497989"));
 uniq.insert(mpz_class("20340123654558979846650894076738519887565453"));
 uniq.insert(mpz_class("105444218720505187697860336410884988326952133"));
 uniq.insert(mpz_class("115744111070402560080508270757486291531965543"));
 uniq.insert(mpz_class("180114633706432652547716264530048736325885553"));
 uniq.insert(mpz_class("276717310961387024036924669692583592489540343"));
 vector<mpz_class>A(uniq.begin(),uniq.end()); cerr<<"classes "<<A.size()<<"\n";
 vector<vector<vector<int>>>roots(A.size(),vector<vector<int>>(P.size()));
 for(int j=0;j<(int)P.size();j++){int p=P[j],iv=inv(mpz_fdiv_ui(M.get_mpz_t(),p),p);
  for(int a=0;a<(int)A.size();a++){int s=mpz_fdiv_ui(A[a].get_mpz_t(),p);auto &R=roots[a][j];for(int x:off)R.push_back((long long)(p-(s+x)%p)*iv%p);
    sort(R.begin(),R.end());R.erase(unique(R.begin(),R.end()),R.end());}}
 const long long blocks=(K+B-1)/B;
 vector<array<unsigned long long,11>> total(A.size());
 #pragma omp parallel
 {
 vector<unsigned char> Z(B); vector<array<unsigned long long,11>> ct(A.size());
 #pragma omp for schedule(dynamic,16)
 for(long long id=0;id<blocks*(long long)A.size();id++){
  int a=id%A.size();long long k=id/A.size()*B;int n=min((long long)B,K-k);fill(Z.begin(),Z.begin()+n,0);
  for(int j=0;j<(int)P.size();j++){int p=P[j],q=k%p;for(int r:roots[a][j]){int z=r-q;if(z<0)z+=p;for(;z<n;z+=p)Z[z]=1;}}
  for(int i=0;i<n;i++)if(!Z[i]){
    ct[a][0]++; mpz_class q=M*mpz_class((unsigned long)(k+i))+A[a];int j=0;
    for(int x:off){mpz_class t=q+x;if(mpz_probab_prime_p(t.get_mpz_t(),18)==0)break;ct[a][++j]++;}
    if(j==10){
      #pragma omp critical
      {cout<<"HIT "<<a<<" "<<k+i<<" "<<q<<"\n"<<flush;}
    }
  }
 }
 #pragma omp critical
 {for(int a=0;a<(int)A.size();a++)for(int j=0;j<11;j++)total[a][j]+=ct[a][j];}
 }
 for(int a=0;a<(int)A.size();a++){cout<<a<<" "<<A[a];for(auto t:total[a])cout<<" "<<t;cout<<"\n";}
}
