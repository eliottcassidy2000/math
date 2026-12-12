#include <bits/stdc++.h>
using namespace std;
using u128=__uint128_t;
int PRIME_CUTOFF=73;
struct Comp{u128 b;vector<int>x;};
string dec(u128 x){if(!x)return"0";string s;while(x){s+=char('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}

static string packed(const vector<int>& x){
 const int L=x.size()-1;
 string a((L+1)/2,0),b(a.size(),0);
 for(int i=0;i<L;i++){
  unsigned char d=(x[i+1]-x[i])/2,e=(x[L-i]-x[L-i-1])/2;
  a[i/2]|=char(d<<(4*(i&1)));b[i/2]|=char(e<<(4*(i&1)));
 }
 return min(a,b);
}
static vector<int> recover(const string &s){
 vector<int>x;x.reserve(2*s.size()+1);x.push_back(0);
 for(unsigned char c:s){
  x.push_back(x.back()+2*(c&15));
  if(c>>4)x.push_back(x.back()+2*(c>>4));
 }
 return x;
}
bool pairScreen(const vector<int>& x,int n);
vector<string> lift(int n) {
 int W=1;vector<int>R{1};
 for(int p:{2,3,5,7,11,13,17,19}){vector<int>Q;for(int j=0;j<p;j++)for(int a:R){int z=a+j*W;if(z%p)Q.push_back(z);}W*=p;R.swap(Q);}
 int a=1;while(a<(int)R.size()&&R[a]-R[a-1]<=18)a++;
 vector<string>D;vector<int>row;unordered_set<string> seen;
 auto flush=[&](){if((int)row.size()>=n)seen.insert(packed(row));row.clear();};
 for(int j=0;j<(int)R.size();j++){int k=j+a,v=R[k%R.size()]+(k>=(int)R.size()?W:0);if(!row.empty()&&v-row.back()>18)flush();row.push_back(v);}flush();
 auto take=[&](int p){
  D.clear();D.reserve(seen.size());
  while(!seen.empty()){auto h=seen.extract(seen.begin());D.push_back(move(h.value()));}
  seen.rehash(0);
  if(p>=61 && p<PRIME_CUTOFF){
   vector<uint8_t> keep(D.size());
   #pragma omp parallel for schedule(dynamic,128)
   for(size_t k=0;k<D.size();k++)keep[k]=pairScreen(recover(D[k]),n);
   size_t out=0;for(size_t k=0;k<D.size();k++)if(keep[k]){
    if(out!=k)D[out]=move(D[k]);++out;
   }
   cerr<<"pre"<<p<<" "<<D.size()<<" -> "<<out<<"\n";D.resize(out);
  }
  cerr<<n<<" p="<<p<<" components="<<D.size()<<'\n';
 };
 take(19);
 for(int p:{23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113}){
  if(p>PRIME_CUTOFF)break;
  for(auto& key:D){
   auto x=recover(key);string().swap(key);int L=x.size();
   vector<vector<int>> I(p);for(int j=0;j<L;j++)I[x[j]%p].push_back(j);
   for(const auto&gone:I){
    if(L-int(gone.size())<n)continue;
    int at=0,old=0;
    auto push=[&](int end,int u){
     int m=end-at-(u-old);if(m<n)return;
     vector<int> y;y.reserve(m);int j=old;
     for(int i=at;i<end;i++){if(j<u&&gone[j]==i)j++;else y.push_back(x[i]);}
     seen.insert(packed(y));
    };
    for(int j=0;j<(int)gone.size();j++){
     int t=gone[j];if(t==0||t==L-1||x[t+1]-x[t-1]>18){push(t,j);at=t+1;old=j+1;}
    }
    push(L,gone.size());
   }
  }
  take(p);
 }
 return D;
}
constexpr int words=8;
using Bits=array<uint64_t,words>;
using Mask=bitset<64*words>;
int lcs(const vector<int>&a,const vector<int>&b){
 Bits masks[2]{},state{};for(int j=0;j<(int)b.size();j++)masks[b[j]][j>>6]|=1ULL<<(j&63);
 for(int z:a){uint64_t carry=1,bor=0;for(int j=0;j<words;j++){
  auto x=masks[z][j]|state[j],y=(state[j]<<1)|carry;carry=state[j]>>63;
  auto d=x-y-bor;auto newbor=(x<y)||(bor&&x==y);state[j]=x&~d;bor=newbor;
 }}
 int out=0;for(auto b:state)out+=__builtin_popcountll(b);return out;
}

int linkedLCS(const vector<int>& a,const vector<int>& b,
              const vector<int>& low,int ai,int bj,int need){
 const int m=a.size(),n=b.size();
 vector<uint8_t> H(m*n); // < 128 for every run reaching the write
 int Q[64*words],V[64*words];
 for(int i=0;i<m;i++){
   int head=0,tail=0;
   for(int j=0;j<n;j++){
     int z=0;
     if(a[i]==b[j]){
       int l=low[ai+i]-ai;if(l<0)l=0;
       for(int k=l;k<i;k++)z=max(z,(int)H[k*n+j]);
       if(++z>=need)return true;
     }
     while(head<tail&&V[tail-1]<=z)tail--;
     Q[tail]=j;V[tail++]=z;
     if(j+1<n){
       int l=low[bj+j+1]-bj;
       while(head<tail&&Q[head]<l)head++;
       H[i*n+j+1]=head<tail?V[head]:0;
     }
   }
 }
 return false;
}


vector<uint16_t> linkedSuffix(const vector<int>& a,const vector<int>& b,
              const vector<int>& hi,int ai,int bj){
 const int m=a.size(),n=b.size();
 vector<uint8_t> H(m*n);
 vector<uint16_t> S((m+1)*(n+1));
 int Q[64*words],V[64*words];
 for(int i=m-1;i>=0;i--){
  int il=min(m-1,hi[ai+i]-ai),head=0,tail=0;
  for(int j=n-1;j>=0;j--){
   int z=0;
   if(a[i]==b[j]){
    for(int k=i+1;k<=il;k++)z=max(z,(int)H[k*n+j]);
    z=min(z+1,128);
   }
   S[i*(n+1)+j]=max<int>(z,max(S[(i+1)*(n+1)+j],S[i*(n+1)+j+1]));
   while(head<tail&&V[tail-1]<=z)tail--;
   Q[tail]=j;V[tail++]=z;
   if(j){
    int jl=hi[bj+j-1]-bj;
    while(head<tail&&Q[head]>jl)head++;
    H[i*n+j-1]=head<tail?V[head]:0;
   }
  }
 }
 return S;
}

bool pairScreen(const vector<int>& x,int n){
 const int E=x.size()-n,J=(n+127)/128;
 if(E+128>64*words)return true;
 vector<vector<int>>row;vector<int>len,low(x.size());
 for(int j=0;j<J;j++){
  const int q=min(128,n-128*j);len.push_back(q);
  vector<int> w;w.reserve(q+E);for(int k=128*j;k<128*j+q+E;k++)w.push_back(((x[k]+1)>>1)&1);
  row.push_back(move(w));
 }
 for(int i=0,l=0;i<(int)x.size();i++){while(x[i]-x[l]>18)l++;low[i]=l;}
 vector<pair<int,pair<int,int>>> order;
 for(int i=0;i<J;i++)for(int j=0;j<i;j++){int z=lcs(row[i],row[j])-len[i];if(z<0)return false;order.push_back({z,{i,j}});}
 sort(order.begin(),order.end());
 for(auto [margin,ij]:order){auto [i,j]=ij;if(!linkedLCS(row[i],row[j],low,128*i,128*j,len[i]))return false;}
 return true;
}
vector<int> nexts(const vector<int>&a){int n=a.size();vector<int>F(2*(n+1),n+1);
 for(int i=n-1;i>=0;i--){F[2*i]=F[2*i+2];F[2*i+1]=F[2*i+3];F[2*i+a[i]]=i+1;}return F;
}
struct T{int i,j,l,m;vector<uint16_t> a;};
struct Result{int answer;uint64_t nodes,calls,rej;string phase;int deepest=0;};
struct Solve{
 const vector<int>&off;int n,E,J,step;vector<int>a,len,buf,known;vector<u128> fm;vector<vector<int>>row,F,C;vector<int>G;vector<T>T0;
 array<vector<int>,129> backwards;
 array<vector<int>,8> up;
 array<vector<int>,86> ranks;
 vector<array<Mask,9>> jump;vector<array<Mask,2>> ok;u128 phase=0;Mask bits;uint64_t nodes=0,calls=0,rej=0;bool guard=false;int deepest=0;
 Solve(const Comp&d,int n,int step):off(d.x),n(n),E(off.size()-n),J((n+127)/128),step(step),buf(128),known(128),fm(128){
  assert(E>=0&&E+128<=64*words);for(int x:off)a.push_back(((int(d.b%4)+x)>>1)&1);for(int i=0;i<J;i++){int z=min(128,n-128*i);len.push_back(z);row.emplace_back(a.begin()+128*i,a.begin()+128*i+z+E);}
  for(int i=0;i<85;i++)fm[i]=u128(1)<<i;
  for(int i=85;i<128;i++)for(int k=0;k<85;k++)if((k&85)==k)fm[i]^=fm[i-85+k];
  for(int i=0;i<128;i++)for(int k=0;k<85;k++)if(fm[i]>>k&1)known[i]=k+1;
  for(int e=0;e<=E;e++)bits.set(e);
  if(step==24)for(int i=85;i<128;i++)assert(known[i]>24);
 }
 int physrej=0;
 bool init(){
  vector<pair<int,pair<int,int>>> order;
  for(int i=0;i<J;i++)for(int j=0;j<i;j++){int z=lcs(row[i],row[j])-len[i];if(z<0)return false;order.push_back({z,{i,j}});}
  sort(order.begin(),order.end());
  vector<int> low(off.size());for(int i=0,l=0;i<(int)off.size();i++){while(off[i]-off[l]>18)l++;low[i]=l;}
  for(auto [margin,ij]:order){auto [i,j]=ij;if(!linkedLCS(row[i],row[j],low,128*i,128*j,len[i])){physrej=1;return false;}}
  vector<int> hi(off.size());for(int i=0,h=0;i<(int)off.size();i++){
    while(h+1<(int)off.size()&&off[h+1]-off[i]<=18)h++;hi[i]=h;
  }
  for(int i=0;i<J;i++)for(int j=0;j<i;j++){
   int m=row[j].size()+1;auto v=linkedSuffix(row[i],row[j],hi,128*i,128*j);
   if(v[0]<len[i])throw runtime_error("inconsistent linked");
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
  if(t)tail(p);int x=0;array<int,16> Y{};
  for(int j=0;j<J;j++){int h=min(p,len[j]);Y[j]=mat(h,j,x);x=Y[j]-h;if(x>E)return false;
   if(t){int k=128*j+h+x;for(int i=h;i<len[j];i++){
    k=known[i]<=p?G[2*k+buf[i]]:k+1;if(k>128*j+i+1+E)return false;
   }x=k-128*j-len[j];}
  }for(const T&t:T0)if(p<t.l&&t.a[Y[t.i]*t.m+Y[t.j]]<t.l-p)return false;return true;
 }
 bool gap(int p){
  if(jump.empty()){
   jump.resize(n);ok.resize(n);
   for(int k=0;k<n;k++)for(int e=0;e<=E;e++){
    int i=k+e;Mask b;b.set(e);ok[k][a[i]]|=b;
    if(k)for(int d=0;d<=e&&d<=8;d++){if(off[i]-off[i-d-1]>18)break;jump[k][d]|=b;}
   }
   up[0].resize(off.size());
   for(int i=0,j=0;i<int(off.size());i++){while(off[i]-off[j]>18)j++;up[0][i]=j;}
   for(int d=1;d<8;d++){up[d].resize(off.size());for(int i=0;i<int(off.size());i++)up[d][i]=up[d-1][up[d-1][i]];}
  }
  calls++;tail(p);Mask R=ok[0][buf[0]];int last=0;
  auto& order=ranks[p];if(order.empty())for(int k=1;k<n;k++)if(known[k%128]<=p)order.push_back(k);
  for(int k:order){
   if(R.none())return false;
   const int h=k-last;Mask Q;
   if(h==1){
    Q=R&jump[k][0];for(int d=1;d<=8;d++)Q|=(R<<d)&jump[k][d];
   }else{
    auto &lower=backwards[h];if(lower.empty()){
     lower.resize(off.size());for(int i=0;i<int(off.size());i++){
      int j=i;for(int d=0;d<8;d++)if((h>>d)&1)j=up[d][j];lower[i]=j;
     }
    }
    const int f=R._Find_first();
    if(lower[k+E]<=last+f)Q=bits&(bits<<f);
    else{
     int j=-1;for(int e=f;e<=E;e++){if(R[e])j=e;if(lower[k+e]<=last+j)Q.set(e);}
    }
   }
   R=Q&ok[k][buf[k%128]];last=k;
  }
  return R.any();
 }
 bool dfs(int p,const array<int,16>&X){
  deepest=max(deepest,p);if(++nodes>100000000){guard=true;return false;}
  for(const T&t:T0)if(p<t.l&&t.a[X[t.i]*t.m+X[t.j]]<t.l-p)return false;
  if(p>=8&&!global(p,p>=64))return false;
  if(step==24&&p==24){if(!gap(p)){rej++;return false;}return true;}
  if(step!=24&&step&&(p==85||(p>=8&&p%step==0))&&!gap(p)){rej++;return false;}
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
  return {yes?1:guard?-1:0,nodes,calls,rej,v,deepest};
 }
};
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):831,step=argc>2?atoi(argv[2]):12;
 if(argc>3)PRIME_CUTOFF=atoi(argv[3]);
 const auto D=lift(n);uint64_t work=0,calls=0,rej=0,mx=0;int cand=0,pass=0,stopped=0,peak=0,deepest=0,physrej=0;
 #pragma omp parallel for schedule(dynamic,64) reduction(+:work,calls,rej,cand,pass,stopped,physrej) reduction(max:mx,peak,deepest)
 for(int idx=0;idx<(int)D.size();idx++){
  const Comp d{1,recover(D[idx])};
  Solve S(d,n,step);auto r=S.run();physrej+=S.physrej;deepest=max(deepest,r.deepest);work+=r.nodes;mx=max(mx,r.nodes);calls+=r.calls;rej+=r.rej;cand+=r.nodes>0;peak=max(peak,int(d.x.size()));
  if(r.answer==1){pass++;
   #pragma omp critical
   {cout<<"witness "<<dec(d.b)<<" "<<r.phase<<endl;}
  }
  if(r.answer==-1)stopped++;
  if((idx+1)%20000==0){
   #pragma omp critical
   {cerr<<"finished-index "<<idx+1<<" thread-work "<<work<<'\n';}
  }

 }
 cout<<"n "<<n<<" comp "<<D.size()<<" peak "<<peak<<" cand "<<cand<<" work "<<work<<" max "<<mx<<" calls "<<calls<<" rejected "<<rej<<" pass "<<pass<<" stopped "<<stopped<<" pairreject "<<physrej<<" deepest "<<deepest<<endl;
}