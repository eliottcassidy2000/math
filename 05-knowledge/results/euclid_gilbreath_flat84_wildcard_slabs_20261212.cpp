
#include <bits/stdc++.h>
using namespace std;
using u128=__uint128_t;
struct Comp{u128 b;vector<int>x;};
string dec(u128 x){if(!x)return"0";string s;while(x){s+=char('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
vector<Comp> lift(int n){
 int W=1;vector<int>R{1};
 for(int p:{2,3,5,7,11,13,17,19}){vector<int>Q;Q.reserve(R.size()*(p-1));for(int j=0;j<p;j++)for(int a:R){int z=a+j*W;if(z%p)Q.push_back(z);}W*=p;R.swap(Q);}
 int a=1;while(a<(int)R.size()&&R[a]-R[a-1]<=18)a++;
 vector<Comp>D;vector<int>row;
 auto flush=[&](){if((int)row.size()>=n){int b=row[0];for(int&i:row)i-=b;D.push_back({(u128)b,move(row)});}row.clear();};
 for(int j=0;j<(int)R.size();j++){int k=j+a,v=R[k%R.size()]+(k>=(int)R.size()?W:0);if(!row.empty()&&v-row.back()>18)flush();row.push_back(v);}flush();
 u128 P=W;
 for(int p:{23,29,31,37,41,43,47,53,59,61,67,71,73}){
  vector<Comp>Q;int step=P%p;
  for(const auto&d:D){int b=d.b%p;const auto&x=d.x;for(int j=0;j<p;j++){
   int delta=(b+j*step)%p, prev=-999;vector<int>v;v.reserve(x.size());
   auto store=[&](){if((int)v.size()>=n){int b2=v[0];vector<int>w=v;for(int&i:w)i-=b2;Q.push_back({d.b+j*P+b2,move(w)});}v.clear();};
   for(int z:x){if((z+delta)%p==0)continue;if(z-prev>18)store();v.push_back(z);prev=z;}store();
  }}
  D.swap(Q);P*=p;cerr<<n<<" p="<<p<<" components="<<D.size()<<'\n';
 }
 return D;
}
using Bits=array<uint64_t,4>;
int lcs(const vector<int>&a,const vector<int>&b){
 Bits masks[2]{},state{};for(int j=0;j<(int)b.size();j++)masks[b[j]][j>>6]|=1ULL<<(j&63);
 for(int z:a){uint64_t carry=1,bor=0;for(int j=0;j<4;j++){
  auto x=masks[z][j]|state[j],y=(state[j]<<1)|carry;carry=state[j]>>63;
  auto d=x-y-bor;auto newbor=(x<y)||(bor&&x==y);state[j]=x&~d;bor=newbor;
 }}
 int out=0;for(auto b:state)out+=__builtin_popcountll(b);return out;
}
vector<int> nexts(const vector<int>&a){int n=a.size();vector<int>F(2*(n+1),n+1);
 for(int i=n-1;i>=0;i--){F[2*i]=F[2*i+2];F[2*i+1]=F[2*i+3];F[2*i+a[i]]=i+1;}return F;
}
struct T{int i,j,l,m;vector<unsigned char> a;};
struct Result{int answer;uint64_t nodes,calls,rej;string phase;};
struct Solve{
 const vector<int>&off;int n,E,J,step;vector<int>a,len,buf,known;vector<u128> fm;vector<vector<int>>row,F,C;vector<int>G;vector<T>T0;
 vector<array<u128,9>> jump;vector<vector<int>> up;map<pair<int,int>,vector<u128>> slabs;vector<array<u128,2>> ok;u128 phase=0,bits=0;uint64_t nodes=0,calls=0,rej=0;bool guard=false;
 Solve(const Comp&d,int n,int step):off(d.x),n(n),E(off.size()-n),J((n+127)/128),step(step),buf(128),known(128),fm(128){
  assert(E>=0&&E<127);for(int x:off)a.push_back(((int(d.b%4)+x)>>1)&1);for(int i=0;i<J;i++){int z=min(128,n-128*i);len.push_back(z);row.emplace_back(a.begin()+128*i,a.begin()+128*i+z+E);}
  for(int i=0;i<85;i++)fm[i]=u128(1)<<i;
  for(int i=85;i<128;i++)for(int k=0;k<85;k++)if((k&85)==k)fm[i]^=fm[i-85+k];
  for(int i=0;i<128;i++)for(int k=0;k<85;k++)if(fm[i]>>k&1)known[i]=k+1;
  bits=(u128(1)<<(E+1))-1;
  if(step==24)for(int i=85;i<128;i++)assert(known[i]>24);
 }
 bool init(){
  for(int i=0;i<J;i++)for(int j=0;j<i;j++)if(lcs(row[i],row[j])<len[i])return false;
  for(int i=0;i<J;i++)for(int j=0;j<i;j++){
   int m=row[j].size()+1;vector<unsigned char>v((row[i].size()+1)*m);
   for(int k=(int)row[i].size()-1;k>=0;k--)for(int h=(int)row[j].size()-1;h>=0;h--)v[k*m+h]=row[i][k]==row[j][h]?1+v[(k+1)*m+h+1]:max(v[k*m+h+1],v[(k+1)*m+h]);
   T0.push_back({i,j,len[i],m,move(v)});
  }
  stable_sort(T0.begin(),T0.end(),[](const T&x,const T&y){return x.a[0]<y.a[0];});
  for(auto &x:row)F.push_back(nexts(x));G=nexts(a);C.assign(129,vector<int>(J*(E+1),-1));return true;
 }
 void tail(int p){for(int i=85;i<128;i++)if(known[i]<=p){auto h=fm[i]&phase;buf[i]=(__builtin_popcountll(uint64_t(h))^__builtin_popcountll(uint64_t(h>>64)))&1;}}
 int mat(int p,int j,int x){
  if(!p)return x;
  int &z=C[p][j*(E+1)+x];if(z>=0)return z;int y=mat(p-1,j,x);
  return z=y>len[j]+E?y:F[j][2*y+buf[p-1]];
 }
 bool global(int p,bool t){
  if(t)tail(p);int x=0;
  for(int j=0;j<J;j++){int h=min(p,len[j]);x=mat(h,j,x)-h;if(x>E)return false;
   if(t){int k=128*j+h+x;for(int i=h;i<len[j];i++){
    k=known[i]<=p?G[2*k+buf[i]]:k+1;if(k>128*j+i+1+E)return false;
   }x=k-128*j-len[j];}
  }return true;
 }
 bool gap(int p){
  if(jump.empty()){
   jump.resize(n);ok.resize(n);
   for(int k=0;k<n;k++)for(int e=0;e<=E;e++){
    int i=k+e;u128 b=u128(1)<<e;ok[k][a[i]]|=b;
    if(k)for(int d=0;d<=e&&d<=8;d++){if(off[i]-off[i-d-1]>18)break;jump[k][d]|=b;}
   }
  }
  if(up.empty()){
   up.assign(8,vector<int>(off.size()));int j=0;for(int i=0;i<(int)off.size();i++){while(j+1<(int)off.size()&&off[j+1]-off[i]<=18)j++;up[0][i]=j;}
   for(int b=1;b<8;b++)for(int i=0;i<(int)off.size();i++)up[b][i]=up[b-1][up[b-1][i]];
  }
  calls++;tail(p);u128 R=known[0]<=p?ok[0][buf[0]]:bits;
  for(int k=1;k<n&&R;k++){
   if(known[k%128]>p){int j=k+1;while(j<n&&known[j%128]>p&&j-k<255)j++;
    auto [it,fresh]=slabs.try_emplace({k,j});auto &maps=it->second;
    if(fresh){maps.resize(E+1);for(int e=0;e<=E;e++){int raw=k-1+e;for(int z=j-k,b=0;z;z>>=1,b++)if(z&1)raw=up[b][raw];int hi=min(E,raw-j+1);if(hi>=e)maps[e]=((u128(1)<<(hi+1))-1)^((u128(1)<<e)-1);}}
    u128 Q=0;while(R){int e=uint64_t(R)?__builtin_ctzll(uint64_t(R)):64+__builtin_ctzll(uint64_t(R>>64));Q|=maps[e];if((Q|(bits^((u128(1)<<e)-1)))==Q)break;R&=R-1;}
    R=Q;k=j-1;continue;
   }
   u128 Q=R&jump[k][0];for(int d=1;d<=8;d++)Q|=(R<<d)&jump[k][d];
   R=known[k%128]<=p?Q&ok[k][buf[k%128]]:Q;
  }
  return R!=0;
 }
 bool dfs(int p,const array<int,16>&X){
  if(++nodes>100000000){guard=true;return false;}
  for(const T&t:T0)if(p<t.l&&t.a[X[t.i]*t.m+X[t.j]]<t.l-p)return false;
  if(p>=8&&!global(p,p>=64))return false;
  if(step<0&&p>=12&&p<=-step&&p%4==0){if(!gap(p)){rej++;return false;}}
  if(step<0&&p>-step&&(p==85||p%12==0)&&!gap(p)){rej++;return false;}
  if(step==24&&p==24){if(!gap(p)){rej++;return false;}return true;}
  if(step>0&&step!=24&&(p==85||(p>=24&&p%step==0))&&!gap(p)){rej++;return false;}
  if(p==85)return true;
  for(int b=0;b<2;b++){
   array<int,16>Y;bool good=true;
   for(int j=0;j<J;j++){Y[j]=p>=len[j]?X[j]:F[j][2*X[j]+b];if(Y[j]>p+1+E)good=false;}
   if(!good)continue;
   buf[p]=b;phase=(phase&~(u128(1)<<p))|(u128(b)<<p);fill(C[p+1].begin(),C[p+1].end(),-1);
   if(dfs(p+1,Y))return true;if(guard)return false;
  }return false;
 }
 Result run(){
  if(!init())return {0,0,0,0,""};array<int,16>X{};bool yes=dfs(0,X);string v;
  if(yes){tail(85);for(int a:buf)v+='0'+a;}
  return {yes?1:guard?-1:0,nodes,calls,rej,v};
 }
};
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):831,step=argc>2?atoi(argv[2]):12;
 const auto D=lift(n);set<string>seen;int sym=0;uint64_t work=0,calls=0,rej=0,mx=0;int cand=0,pass=0,stopped=0,peak=0,idx=0;
 for(const Comp&d:D){
  string key;for(int i=1;i<(int)d.x.size();i++)key+=char(d.x[i]-d.x[i-1]);string rev(key.rbegin(),key.rend());if(rev<key)key=move(rev);if(!seen.insert(move(key)).second){sym++;continue;}
  auto r=Solve(d,n,step).run();work+=r.nodes;mx=max(mx,r.nodes);calls+=r.calls;rej+=r.rej;cand+=r.nodes>0;peak=max(peak,int(d.x.size()));
  if(r.answer==1){pass++;cout<<"witness "<<dec(d.b)<<" "<<r.phase<<endl;}
  if(r.answer==-1)stopped++;
  if(++idx%2000==0)cerr<<"checked "<<idx<<" work "<<work<<" calls "<<calls<<" passes "<<pass<<'\n';
 }
 cout<<"n "<<n<<" comp "<<D.size()<<" sym "<<sym<<" peak "<<peak<<" cand "<<cand<<" work "<<work<<" max "<<mx<<" calls "<<calls<<" rejected "<<rej<<" pass "<<pass<<" stopped "<<stopped<<endl;
}
