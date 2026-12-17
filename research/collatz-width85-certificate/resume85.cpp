#include <bits/stdc++.h>
using namespace std;
using I=__int128_t;using U=__uint128_t;
I P2[125],P3[86];
string st(I x){if(!x)return "0";bool neg=x<0;if(neg)x=-x;string s;while(x){s+=char('0'+x%10);x/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
I mod(I a,I m){I z=a%m;return z<0?z+m:z;}
I inv(I a,I m){I b=m,x=1,y=0;for(a=mod(a,m);b;){I q=a/b,c=a%b,z=x-q*y;a=b;b=c;x=y;y=z;}if(a!=1)abort();return mod(x,m);}
bool loc(I n,int N,I H){if(!n)return true;int v=0;for(;!(n&1);v++)n>>=1;return !(v&1)&&((U(n)*U(H))&(U(P2[min(3,N-v)])-1))==1;}
string chosen; bool resume=false; U after=0; int L,j,r,g,t0,bits,d;I A,D,Bmark, m0,rhs[86][86],mm[86];bool cut[86][86],below[86][86];unsigned long long nheight,ndyad,nmask;
vector<bool> smask;I inv3[86];

struct Prime{int p;vector<pair<int,uint64_t>>x;vector<bool>S;};
vector<Prime> bank;
vector<vector<uint64_t>> tabgate[86];
void make_bank(){
 const long long E[]={4920977179LL,13043710528LL,5666050279LL,12298637428LL}, ES[]={23573,64920,89109,130456};
 for(int p=5;p<=1000;p+=2){
  bool isp=true;for(int t=2;t*t<=p;++t)if(p%t==0)isp=false;
  if(!isp)continue;
  vector<bool>S(p);for(int i=0;i<p;++i)S[i*i%p]=true;
  vector<int>x;int u=1,v=1;do{x.push_back(v*v%p);int uu=(5*u+12*v)%p;v=(2*u+5*v)%p;u=uu;}while(u!=1||v!=1);
  int d=x.size();
  if(d%2==0&&equal(x.begin(),x.begin()+d/2,x.begin()+d/2)){d/=2;x.resize(d);}
  int g1=gcd<long long>(d,14755320498LL),g2=gcd(d,131072);
  map<int,uint64_t> masks;for(int i=0;i<d;++i){
   uint64_t mask=0;int id=0;
   for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(E[a]%2==ES[b]%2){
    if(E[a]%g1==i%g1&&ES[b]%g2==i%g2)
     for(int t=0;t<7;++t)if(t%gcd(d,7)==i%gcd(d,7))mask|=1ull<<(7*id+t);
    ++id;
   }
   if(mask)masks[x[i]]|=mask;
  }
  vector<pair<int,uint64_t>> keep(masks.begin(),masks.end());bank.push_back({p,move(keep),move(S)});
 }
 sort(bank.begin(),bank.end(),[](auto&a,auto&b){return make_pair(a.x.size(),a.p)<make_pair(b.x.size(),b.p);});
}
bool gate(int h,I ca,I co){
 uint64_t alive=(1ull<<56)-1;
 for(size_t k=0;k<bank.size();++k){
  auto& a=bank[k];int p=a.p;auto& arr=tabgate[h][k];
  if(arr.empty()){
   arr.assign(p,false);
   int F=int(mod(P3[h],p)*D*(14755320499LL%p)%p),u=int(mod(ca,p)*(8*mod(P3[20],p))*F%p);
   int v=int(mod(ca,p)*(92064214136LL%p)*F%p),w=int(D*(14755320499LL%p)*F%p);
   for(int t=0;t<p;++t)for(auto [x,mask]:a.x)if(a.S[(u*x+v+w*t)%p])arr[t]|=mask;
  }
  alive&=arr[int(mod(co,p))];if(!alive)return false;
 }
 return true;
}

unsigned long long remain;
static signed char best[86][1048576];
unsigned norm3[86];
int floorH;
void build(){
 const unsigned M=1048576, R=M-1, inv3=699051;
 for(unsigned u=0;u<M;u++)best[0][u]=smask[(u-d)&R]?0:-100;
 for(int n=1;n<=L;++n)for(unsigned u=0;u<M;u++){
   unsigned v=(2*u)&R,w=((2*u-1)*inv3)&R;
   best[n][u]=max<int>(best[n-1][v],1+best[n-1][w]);
 }
 floorH=0;while((A*P2[L])/D>=P3[floorH])++floorH;
 for(int h=0;h<L&&h<81;++h)norm3[h]=unsigned(inv(P3[h],1048576));
}
void dfs(int l,int h,I c,U word){
 if(resume && ((after>>(L-l))>word || (l==L && after==word))) return;
 if(cut[l][h])return;
 if(h+best[L-l][(unsigned(c)*norm3[h])&1048575]<floorH)return;
 if(l==L){
  if(!below[l][h])return;
  nheight++;
  if(h>=78) abort();
  I H=P3[h],co=c-d*H,ca=A*(P2[l]+H);
  unsigned ix=unsigned(U(co)*U(inv3[h]))&(smask.size()-1);
  if(!smask[ix])return;
  nmask++;
  int v=0;for(I u=co;!(u&1);u/=2)++v;
  for(int k=7;k<=max(7,(v+j+5)/3);++k){
   int t=3*k-j,N=t+3;if(N>=125)abort();U mask=U(P2[N])-1; I z=I((U(ca)*U(P2[t])+U(co))&mask);
   if(loc(z,N,H)){
    ndyad++;if(!gate(h,ca,co))return;remain++;cout<<j<<" "<<l<<" "<<h<<" "<<st(c)<<" "<<st(ca)<<" "<<st(co)<<" "<<st(I(word))<<"\n";break;
   }
  }
  return;
 }
 if(l>=int(chosen.size()) || chosen[l]=='0')dfs(l+1,h,2*c,word<<1);
 I c1=2*c-P3[h];
 if((l>=int(chosen.size()) || chosen[l]=='1') && (h>=g+22||mod(c1,mm[h+1])==rhs[l+1][h+1]))dfs(l+1,h+1,c1,(word<<1)+1);
}
int main(int argc,char**argv){
 if(argc>3)chosen=argv[3];
 if(argc>4){resume=true;for(char* p=argv[4];*p;++p){if(*p<'0'||*p>'9')abort();after=10*after+(*p-'0');}}
 P2[0]=P3[0]=1;for(int i=1;i<125;i++)P2[i]=2*P2[i-1];for(int i=1;i<81;i++)P3[i]=3*P3[i-1];
 make_bank();
 for(L=atoi(argv[1]);L<=atoi(argv[2]);++L)for(r=1;r<=1;++r){
  j=3+r;g=2+r;D=P2[j];A=P3[g];d=r==1?7:10;t0=21-j;bits=t0+3;
  int M=1<<bits, delta=int((A*P2[t0])%M);vector<bool>S(M);smask.assign(M,false);
  for(unsigned x=0;x<unsigned(M);++x)S[(U(x)*x)&(M-1)]=true;
  for(int x=0;x<M;++x)smask[x]=S[x]||S[(x+delta)&(M-1)];
  for(int h=0;h<L;++h)mm[h]=P3[min(h,g+22)];
  for(int h=0;h<L&&h<81;++h)inv3[h]=inv(P3[h],M);
  I P=14755320499LL,J=P3[20],K=92064214136LL,dt=P3[g+22];Bmark=mod((32*J+K)*inv(P,dt),dt);
  for(int l=1;l<=L;l++)for(int h=0;h<l;h++){
   rhs[l][h]=mod(-mod(A*P2[l],dt)*mod(Bmark*inv(D,dt),dt),mm[h]);
   cut[l][h]=(h+L-l<81&&((A*P2[L]-1)/D>=P3[h+L-l]));
   below[l][h]=(h>=81||((A*P2[l])/D<P3[h]));
  }
  nheight=ndyad=nmask=remain=0;for(auto& x:tabgate){x.clear();x.resize(bank.size());}
  build();dfs(1,0,-2*d,0);
  cerr<<"L="<<L<<" j="<<j<<" height="<<nheight<<" suffix="<<nmask<<" dyad="<<ndyad<<" reduced="<<remain<<"\n";
 }
}


