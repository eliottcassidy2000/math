#include <bits/stdc++.h>
using namespace std;using U=__uint128_t;using Q=uint64_t;
struct H{size_t operator()(U x)const{Q a=x,b=x>>64;a^=a>>31;a*=0x9e3779b97f4a7c15ULL;b^=b>>29;b*=0x85ebca6b27d4eb2fULL;return a^(b+(a<<7));}};
int P[6]={1,3,9,27,81,243};int V[243][5],A[243][243],R[243],N[243],I[243];
vector<int>D;uint16_t masks[116];U cover[16],one[116];unordered_map<U,U,H> packet;unordered_set<U,H> W;
Q nodes=0;int swaps[120][5],np=0;
int bit(U x){return (Q)x?__builtin_ctzll((Q)x):64+__builtin_ctzll((Q)(x>>64));}
int pc(U x){return __builtin_popcountll((Q)x)+__builtin_popcountll((Q)(x>>64));}
U low(U x){return x&-x;}
U dirbit(int v){int i=I[N[v]];return i<0?0:one[i];}
void dfs(U avail,U selected,uint16_t hit,int k){
 nodes++;
 if(k==5){if(hit==65535) W.insert(selected);return;}
 U bad=0;for(U sub=selected;;sub=(sub-1)&selected){auto it=packet.find(sub);if(it!=packet.end())bad|=it->second;if(!sub)break;}
 avail&=~bad;
 if(pc(avail)<5-k)return;
 U choices=avail;
 if(hit!=65535){
  int top=127;
  for(int j=0;j<16;j++)if(!(hit>>j&1)){U p=avail&cover[j];if(!p)return;int c=pc(p);if(c<top)top=c,choices=p;}
 }
 for(U left=choices;left;left^=low(left)){
  U b=low(left);int j=bit(b);avail^=b;dfs(avail,selected|b,hit|masks[j],k+1);
 }
}
void warm(){
 fill(I,I+243,-1);
 for(int i=0;i<243;i++)for(int j=0;j<5;j++)V[i][j]=i/P[j]%3;
 for(int i=0;i<243;i++){
  int f=0;for(int j=0;j<5;j++){R[i]+=((3-V[i][j])%3)*P[j];if(!f)f=V[i][j];}
  N[i]=f==2?R[i]:i;
  if(i&&N[i]==i&&find(P,P+5,i)==P+5){I[i]=D.size();D.push_back(i);}
  for(int j=0;j<243;j++)for(int k=0;k<5;k++)A[i][j]+=((V[i][k]+V[j][k])%3)*P[k];
 }
 for(int i=0;i<(int)D.size();i++)one[i]=(U)1<<i;
 for(int i=0;i<(int)D.size();i++)for(int u=0;u<16;u++){
  int t=V[D[i]][0];for(int j=1;j<5;j++)t+=V[D[i]][j]*(1+(u>>(j-1)&1));
  if(!(t%3))masks[i]|=1<<u,cover[u]|=one[i];
 }
 for(int i=1;i<243;i++)for(int j=i+1;j<243;j++){
  U b=dirbit(i)|dirbit(j)|dirbit(A[i][R[j]]);
  for(int k=j+1;k<243;k++){
   U x=b|dirbit(k)|dirbit(A[i][R[k]])|dirbit(A[j][R[k]]);
   if(pc(x)>5)continue;
   if(!x)throw runtime_error("basis K4");
   for(U t=x;t;t^=low(t))packet[x^low(t)]|=low(t);
  }
 }
 int perm[5]={0,1,2,3,4};do{copy(perm,perm+5,swaps[np++]);}while(next_permutation(perm,perm+5));
}
int orbit(const vector<int>&s){
 int gone=0;
 for(int bm=0;bm<1024;bm++)if(__builtin_popcount(bm)==5){
  int basis[5],bi=0;for(int j=0;j<10;j++)if(bm>>j&1)basis[bi++]=s[j];
  int X[243]={0},rev[243];fill(rev,rev+243,-1);int n=1;
  for(int j=0;j<5;j++){for(int i=0;i<n;i++)X[i+n]=A[X[i]][basis[j]],X[i+2*n]=A[X[i]][R[basis[j]]];n*=3;}
  bool full=true;for(int j=0;j<243;j++){if(rev[X[j]]!=-1){full=false;break;}rev[X[j]]=j;}if(!full)continue;
  int extra[5],ei=0;for(int j=0;j<10;j++)if(!(bm>>j&1))extra[ei++]=rev[s[j]];
  for(int q=0;q<np;q++)for(int sg=0;sg<16;sg++){
   U bits=0;for(int j=0;j<5;j++){int u=0;for(int k=0;k<5;k++){int v=V[extra[j]][swaps[q][k]];if(k&&(sg>>(k-1)&1))v=(3-v)%3;u+=v*P[k];}int i=I[N[u]];if(i<0)throw runtime_error("lost extra");bits|=one[i];}
   gone+=W.erase(bits);
  }
 }
 return gone;
}

static int phase(int a,int x){int s=0;for(int j=0;j<5;j++)s+=V[a][j]*V[x][j];return s%3;}
void colors(const vector<int>&s,int la,int lb,int R0,const string &bits){
 if(bits.size()!=90||bits.find_first_not_of("01")!=string::npos)throw runtime_error("bad word");
 int q[243],map[243],rev[243];fill(map,map+243,-1);
 set<int> seen;for(int x=0;x<243;x++)seen.insert(q[x]=phase(la,x)+3*phase(lb,x));
 if(seen.size()!=9)throw runtime_error("phase map not surjective");
 vector<int> W;for(int j=0;j<10;j++){
  int u=s[j];if(!q[u])throw runtime_error("zero phase direction");
  W.push_back(u);W.push_back(R[u]);map[u]=map[R[u]]=j;rev[u]=0;rev[R[u]]=1;
 }
 auto pos=[&](int i,int j,int p){int d=A[j][R[i]],h=q[rev[d]?j:i];return 9*map[d]+(p%3+h%3)%3+3*((p/3+h/3)%3);};
 set<array<int,3>> used;
 for(int u:W)for(int v:W)if(u<v&&map[A[v][R[u]]]>=0)for(int p=0;p<9;p++){
  array<int,3> z={pos(0,u,p),pos(0,v,p),pos(u,v,p)};
  if(bits[z[0]]==bits[z[1]]&&bits[z[1]]==bits[z[2]])throw runtime_error("mono");
  sort(z.begin(),z.end());used.insert(z);
 }
 if((int)used.size()!=R0)throw runtime_error("bad clause count");
}
int main(int argc,char**argv){
 if(argc!=2)throw runtime_error("give palette CSV");
 warm();dfs(((U)1<<D.size())-1,0,0,0);
 if(W.size()!=13254160)throw runtime_error("winner count");
 ifstream f(argv[1]);if(!f)throw runtime_error("open certificates");
 string line,field;int checked=0;
 while(getline(f,line)){
  if(line.empty()||line[0]=='#')continue;
  vector<string>T;stringstream ss(line);while(getline(ss,field,','))T.push_back(field);
  if(T.size()!=15)throw runtime_error("bad certificate row");
  int count=stoi(T[0]);vector<int>s;U X=0;
  for(int j=1;j<=10;j++){
   int u=stoi(T[j]);s.push_back(u);if(j<=5&&u!=P[j-1])throw runtime_error("basis order");
   if(j>5){if(I[u]<0)throw runtime_error("bad direction");X|=one[I[u]];}
  }
  if(!W.count(X))throw runtime_error("spurious or repeated orbit");
  colors(s,stoi(T[11]),stoi(T[12]),stoi(T[13]),T[14]);
  if(orbit(s)!=count)throw runtime_error("orbit count");
  checked++;
 }
 if(checked!=177||!W.empty())throw runtime_error("incomplete");
 cout<<checked<<" two-coordinate templates cover all 13254160 blocked rank-five sets\n";
}
