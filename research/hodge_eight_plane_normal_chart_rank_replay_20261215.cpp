#include <bits/stdc++.h>
using namespace std; const int P=101; using Pair=pair<int,int>;
int U[6]={1,32,1024,32768,1048576,33554432},iv[101]; vector<Pair> F[6], H;
void mon(vector<int>& set,int i,int d,int pa,int z){ if(i==5){if((pa+d)%2==0)set.push_back(z+d*U[i]);return;} for(int a=0;a<=d;a++)mon(set,i+1,d-a,pa+(i>=3?a:0),z+a*U[i]);}
vector<int> mon(int d,int pa){vector<int> t; if(d>=0)mon(t,0,d,pa,0);return t;}
struct R{vector<vector<uint8_t>> B; unordered_map<int,int> T;int n,r=0;
 R(vector<int> m):B(m.size()),n(m.size()){reverse(m.begin(),m.end());T.reserve(2*n);for(int i=0;i<n;i++)T[m[i]]=i;}
 void add(vector<Pair> const& f,int m){vector<int> u(n);for(auto [z,k]:f)if(k)u[T.at(z+m)]=k;
 for(int i=0;i<n;i++){int k=u[i];if(!k)continue; if(B[i].empty()){B[i].resize(n-i);for(int j=i;j<n;j++)B[i][j-i]=u[j]*iv[k]%P;r++;return;} auto *b=B[i].data();for(int j=i+1;j<n;j++)u[j]=(u[j]+(P-k)*b[j-i])%P;}
 }
};
int main(int argc,char**argv){for(int j=1;j<P;j++)for(int k=1;k<P;k++)if(j*k%P==1)iv[j]=k; int a[6],v;const int A=3*U[0]+3*U[3];
 while(cin>>a[0]>>a[1]>>a[2]>>a[3]>>a[4]>>a[5]>>v){int z=0;for(int j=0;j<6;j++)z+=a[j]*U[j];for(int j=0;j<6;j++)if(a[j])F[j].push_back({z-U[j],a[j]*v%P});if(a[0]>=2)H.push_back({A+z-2,a[0]*(a[0]-1)*v%P});}
 if(argc==2 && string(argv[1])=="square"){auto rows=mon(6,0), ms=mon(3,0); R t(rows);
for(int i=0;i<6;i++)for(int m:mon(1,i<3?0:1))t.add(F[i],m);
vector<vector<Pair>> eq(t.n); int n=ms.size();
for(int i=0;i<n;i++)for(int j=i;j<n;j++){vector<int> u(t.n);u[t.T.at(ms[i]+ms[j])]=(i==j?1:2);for(int z=0;z<t.n;z++){int k=u[z];if(!k)continue;if(t.B[z].empty())eq[z].push_back({i*1024+j*32,k});else{auto *b=t.B[z].data();for(int l=z+1;l<t.n;l++)u[l]=(u[l]+(P-k)*b[l-z])%P;}}}

const int d=3;
vector<int> rr;for(int i=0;i<n;i++)for(int j=i;j<n;j++)for(int k=j;k<n;k++)rr.push_back(i*1024+j*32+k);
R o(rr);for(auto& e:eq)if(!e.empty())for(int l=0;l<n;l++){vector<Pair> E;for(auto [c,k]:e){array<int,3> ar={c/1024,c/32%32,l};sort(ar.begin(),ar.end());E.push_back({ar[0]*1024+ar[1]*32+ar[2],k});}o.add(E,0);}
cout<<"square Jacobian "<<t.r<<", cubic equation span "<<o.r<<"/"<<o.n<<"\n";
int remaining=0;for(int i=0;i<n;i++){
 vector<int> u(o.n);u[o.T.at(i*1057)]=1;bool yes=true;
 for(int j=0;j<o.n;j++){int x=u[j];if(!x)continue;if(o.B[j].empty()){yes=false;break;}for(int z=j+1;z<o.n;z++)u[z]=(u[z]+(P-x)*o.B[j][z-j])%P;}
 if(!yes){remaining++;int hits=0;for(auto &e:eq)for(auto [a,k]:e)if(a==i*1056&&k)hits++;cout<<"remaining variable "<<i<<", exponent encoding "<<ms[i]<<", detecting quadrics "<<hits<<"\n"; if(!hits)return 2;}
}
if(remaining>1)return 3;
 return 0;}
 for(int it=1;it<argc;it++){int s=atoi(argv[it]),L=2*s+10;R t(mon(L,1));for(int i=0;i<6;i++){for(int m:mon(L-5,i<3?1:0))t.add(F[i],m);};int j=t.r;for(int m:mon(2*s,0))t.add(H,m);
 cout<<s<<" J "<<j<<" aug "<<t.r<<" rows "<<t.n<<" D "<<mon(2*s,0).size()<<endl;
 }
}