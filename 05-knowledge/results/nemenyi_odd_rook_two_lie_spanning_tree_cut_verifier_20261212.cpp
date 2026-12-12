
#include <bits/stdc++.h>
using namespace std; using U=__uint128_t;
using E=pair<int,int>;using State=vector<pair<U,int>>;
int m,n,N; U FULL;vector<E> Q;vector<U> adr; unordered_map<string,bool> memo;
int parity(U x){return __builtin_parityll((uint64_t)x)^__builtin_parityll((uint64_t)(x>>64));}
string canon(const State& a,int h){
 State b=a;U x=b[0].first;for(auto& s:b)s.first^=x;sort(b.begin(),b.end());
 string z;z+=char(h);for(auto [v,c]:b){z.append((char*)&v,16);z+=char(c);}return z;
}
bool solve(const State& S,int h){
 if(S.size()<=1)return true;if(!h)return false;
 int w=0;for(auto [x,b]:S)w+=1+(b>=1?h:0)+(b>=2?h*(h-1)/2:0);if(w>1<<h)return false;
 const auto key=canon(S,h);if(auto it=memo.find(key);it!=memo.end())return it->second;
 unordered_set<uint64_t> seen;const int k=S.size();assert(k<=63);
 for(U e:adr){
  uint64_t z=0;for(int i=0;i<k;i++)if(parity(S[i].first&e))z|=1ull<<i;
  if(z&1)z^=(1ull<<k)-1;if(!z||!seen.insert(z).second)continue;
  bool ok=true;
  for(int a=0;a<2;a++){
   State T;
   for(int i=0;i<k;i++){auto [x,b]=S[i];b-=((z>>i)&1)!=a;if(b>=0)T.push_back({x,b});}
   if(!solve(T,h-1)){ok=false;break;}
  }
  if(ok){memo.emplace(key,1);return true;}
 }
 memo.emplace(key,0);return false;
}
vector<E> bank(int step,int mode){
 const int old=m-1;vector<E> E0;
 for(int i=0;i<old;i++)for(int j=0;j<n;j++)E0.push_back({i*n+j,i*n+(j+1)%n});
 for(int j=0;j<n;j++){
  vector<E> col;if(j==n-1)for(int i=0;i<old/2;i++)col.push_back({i*n+j,(i+old/2)*n+j});
  else for(int i=j%2;i<old;i+=2)col.push_back({i*n+j,((i+1)%old)*n+j});
  auto [a,b]=col[(mode==0?col.size()-1:mode==1?0:(j/2)%col.size())];
  for(auto [u,v]:col)if(u!=a||v!=b)E0.push_back({u,v});
  E0.push_back({a,old*n+j});E0.push_back({old*n+j,b});
 }
 vector<int> C;for(int j=0;j<n;j++)C.push_back(old*n+step*j%n);
 for(int j=0;j<n-1;j+=2)E0.push_back({C[j],C[j+1]});
 E0.push_back({C[n-2],C[n-1]});return E0;
}

struct Bits {
 uint64_t w[3]{};
 void add(int n){w[n>>6]|=1ull<<(n&63);}
 int count()const{return __builtin_popcountll(w[0])+__builtin_popcountll(w[1])+__builtin_popcountll(w[2]);}
 Bits operator^(const Bits &b)const{return {{w[0]^b.w[0],w[1]^b.w[1],w[2]^b.w[2]}};}
 bool operator==(const Bits &b)const{return w[0]==b.w[0]&&w[1]==b.w[1]&&w[2]==b.w[2];}
};
struct Res{int cuts,patterns,bad,largest;uint64_t checked;};
Res test(const vector<E>& H){
 int M=H.size();vector<vector<int>> A(N);
 for(auto [a,b]:H){A[a].push_back(b);A[b].push_back(a);}
 vector<U> shore;vector<int> seen(N);
 auto dfs=[&](auto&& f,int u)->U{
  seen[u]=1;U x=U(1)<<u;
  for(int v:A[u])if(!seen[v]){U y=f(f,v);x|=y;shore.push_back(y);}
  return x;
 };
 if(dfs(dfs,0)!=FULL)throw logic_error("disconnected");
 vector<Bits> rows;
 for(U x:shore){Bits u;for(int j=0;j<M;j++)if(parity(x&((U(1)<<H[j].first)|(U(1)<<H[j].second))))u.add(j);rows.push_back(u);}
 vector<pair<U,Bits>> C;uint64_t tested=0;
 auto walk=[&](auto&& f,int j,int h,U x,Bits r)->void{
  tested++;if(r.count()<=4)C.push_back({x,r});
  if(h)for(int i=j;i<(int)rows.size();i++)f(f,i+1,h-1,x^shore[i],r^rows[i]);
 };
 walk(walk,0,4,0,Bits{});
 memo.clear();int bad=0,Z=0,largest=0;
 auto run=[&](Bits r){
  Z++;State a;for(auto [x,w]:C){int b=(r^w).count();if(b<=2)a.push_back({x,2-b});}
  largest=max(largest,(int)a.size());sort(a.begin(),a.end());
  if(!solve(a,4))bad++;
 };
 run(Bits{});for(int i=0;i<M;i++){Bits x;x.add(i);run(x);for(int j=i+1;j<M;j++){Bits y=x;y.add(j);run(y);}}
 return {(int)C.size(),Z,bad,largest,tested};
}
int main(int argc,char**argv){
 m=atoi(argv[1]);n=atoi(argv[2]);N=m*n;assert(N<128&&m%2&&n%2&&n>=3);FULL=(U(1)<<N)-1;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(i%n==j%n||i/n==j/n){Q.push_back({i,j});adr.push_back((U(1)<<i)|(U(1)<<j));}
 const auto F=bank(2,0);const int c=n-4;
 vector<E> H;int removed=0;
 for(auto [a,b]:F){
  if(N==9 ? (a==6&&b==8)||(a==8&&b==7)
          : (a==0&&b==1)||(a==(m-2)*n+c&&b==(m-1)*n+c)){removed++;continue;}
  H.push_back({a,b});
 }
 if(removed!=2)throw logic_error("omission");
 auto r=test(H);
 cout<<m<<"x"<<n<<" opt? "<<(r.bad==0)<<" queries "<<H.size()+4<<" cuts "<<r.cuts<<" patterns "<<r.patterns<<" bad "<<r.bad<<" maxcandidates "<<r.largest<<" cuttests "<<r.checked<<endl;
 return r.bad?1:0;
}
