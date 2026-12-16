#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U=uint64_t; using I=__int128_t; using W=__uint128_t;
U mod(I x,U p){I t=x%(I)p;return t<0?t+p:t;}
U mul(U a,U b,U m){return W(a)*b%m;}
U pw(U a,U n,U p){U r=1;while(n){if(n&1)r=mul(r,a,p);a=mul(a,a,p);n>>=1;}return r;}
bool prime(U n){if(n<2)return false;for(U p:{2,3,5,7,11,13,17,19,23,29,31,37})if(n%p==0)return n==p;
 U d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
 for(U a:{2,325,9375,28178,450775,9780504,1795265022}){if(a%n==0)continue;U x=pw(a%n,d,n);if(x==1||x==n-1)continue;
 bool ok=false;for(int k=1;k<s;k++){x=mul(x,x,n);if(x==n-1){ok=true;break;}}if(!ok)return false;}return true;}
U split(U n){if(n%3==0)return 3;for(U c=1;;c++){auto f=[&](U a)->U{return (W(a)*a+c)%n;};U x=2,y=2,g=1;while(g==1){x=f(x);y=f(f(y));g=gcd(n,x>y?x-y:y-x);}if(g!=n)return g;}}
void fac(U n,map<U,int>& F){if(n==1)return;if(prime(n)){F[n]++;return;}U p=split(n);fac(p,F);fac(n/p,F);}
map<U,int> cache[41][41];bool ready[41][41];
U P[42];constexpr I B0=I(1)<<21;
struct Tape{U w,r;int l,h,g,j;I a,b,d;};
vector<Tape>S[3];U exc[3]={},checks[3]={};int L,j,z;
bool guard(I b,I d,int l,int h){
 I C=(b-z*d)/(I(1)<<j),D=d/(I(1)<<j);
 if(C){I c=C;int v=0;while(!(c&1)){c/=2;v++;}if(v<17){if((v&1)||mod(c*D,8)!=1)return false;}else exc[j]++;}
 else exc[j]++;
 if(!ready[l][h]){fac((1ULL<<l)+P[h],cache[l][h]);ready[l][h]=true;}
 for(auto [p,e]:cache[l][h]){int v=0;I c=C;while(v<e&&c%p==0){v++;c/=p;}if(v!=e&&((v&1)||pw(mul(mod(c,p),mod(D,p),p),(p-1)/2,p)!=1))return false;}
 return true;
}
void dfs(int l,int h,I a,I b,I d,U w){
 U g=P[min(h,j)];if(b%g)return;
 if(a<d){
  if(a*B0+b>=(B0-5)*d){cerr<<"height issue\n";exit(3);}
  if(h>j&&guard(b,d,l,h)){
   U m=P[h-j], R=mul(mod(-b/g,m),pw(mod(a/g,m),2*(m/3)-1,m),m);
   S[j].push_back({w,R,l,h,h-j,j,a,b,d});
  }
 }else{
  if(a*B0+b<(B0-5)*d){cerr<<"slope issue\n";exit(4);}
  int s=L-l;if(s){I A=a*(I(1)<<s),D=d*P[s],B=(I(1)<<s)*(b-d)+D;
   if(A>=D && A*B0+B>=(B0-5)*D)return;}
 }
 if(l<L){dfs(l+1,h,2*a,2*b,d,w*2);dfs(l+1,h+1,2*a,2*b-d,3*d,w*2+1);}
}
string dec(I n){if(!n)return "0";if(n<0)return "-"+dec(-n);string r;for(;n;n/=10)r.push_back('0'+n%10);reverse(r.begin(),r.end());return r;}
void print(const Tape&t){string s;for(int i=t.l-1;i>=0;i--)s.push_back('0'+(t.w>>i&1));cout<<t.l<<" "<<s<<" "<<t.r<<" "<<P[t.g]<<" "<<dec(t.a)<<" "<<dec(t.b)<<" "<<dec(t.d);}
struct Group{unordered_map<U,vector<int>> exact[41];};
int main(int argc,char**argv){
 L=stoi(argv[1]);P[0]=1;for(int i=1;i<=40;i++)P[i]=P[i-1]*3;
 for(j=1;j<=2;j++){z=j==1?7:10;dfs(1,0,2*P[j],-2*I(z)*(1<<j),1<<j,0);cerr<<"landing "<<j<<" total "<<S[j].size()<<" dyadic-high-conservative "<<exc[j]<<"\n";}
 U count[3][3]={};for(j=1;j<=2;j++)for(auto t:S[j])count[j][t.r%3]++;
 for(int i=0;i<3;i++)cout<<"lane "<<i<<" "<<count[1][i]<<" "<<count[2][i]<<"\n";
 Group ix;for(int i=0;i<(int)S[1].size();i++){auto&t=S[1][i];ix.exact[t.g][t.r].push_back(i);}
 // Exact tables with shorter or equal first cylinder. A second pass finds longer first cylinders.
 U n=0;auto emit=[&](const Tape&a,const Tape&b){n++;if(n<=2000){cout<<"PAIR ";print(a);cout<<" | ";print(b);cout<<"\n";}};
 for(auto&b:S[2])for(int k=1;k<=b.g;k++){auto it=ix.exact[k].find(b.r%P[k]);if(it!=ix.exact[k].end())for(int i:it->second)emit(S[1][i],b);}
 Group iy;for(int i=0;i<(int)S[2].size();i++){auto&t=S[2][i];iy.exact[t.g][t.r].push_back(i);}
 for(auto&a:S[1])for(int k=1;k<a.g;k++){auto it=iy.exact[k].find(a.r%P[k]);if(it!=iy.exact[k].end())for(int i:it->second)emit(a,S[2][i]);}
 cout<<"COUNT "<<n<<"\n";
}