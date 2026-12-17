#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
using L=long long;
struct Score {L r; int k,e;};
struct Result {L r,k,e; int len,state;};
const Score bad={-(1LL<<60),0,0};
inline Score best(Score x,Score y){
 if(x.r!=y.r)return x.r>y.r?x:y;
 if(x.k!=y.k)return x.k>y.k?x:y;
 return x.e<=y.e?x:y;
}
inline Score add(Score x,L gain,int loss){x.r+=gain;++x.k;x.e+=loss;return x;}
vector<vector<int>> cycles;
void enumerate(int start,vector<int> v,unsigned mask){
 cycles.push_back(v);
 for(int i=start+1;i<4;i++)if(!(mask>>i&1)){v.push_back(i);enumerate(start,v,mask|(1u<<i));v.pop_back();}
}
int main(int argc,char**argv){
 int lim=argc>1?stoi(argv[1]):19;
 vector<int> ps; int W=2;for(int p:{3,5,7,11,13,17,19,23})if(p<=lim){ps.push_back(p);W*=p;}
 vector<unsigned char> bits;for(int x=1;x<W;x+=2){bool yes=true;for(int p:ps)if(x%p==0){yes=false;break;}if(yes)bits.push_back((x>>1)&1);}
 const L F=bits.size();for(int j=0;j<4;j++)enumerate(j,{j},1u<<j);
 map<pair<L,L>,Result> cache;
 auto scan=[&](L A,L B){
  auto key=make_pair(A,B);
  auto q=cache.find(key);if(q!=cache.end())return q->second;
  array<array<Score,4>,4> M;
  for(int s=0;s<4;s++){
   Score u=bad,v=bad,w=bad,z=bad;
   if(s==0)u={0,0,0};if(s==1)v={0,0,0};if(s==2)w={0,0,0};if(s==3)z={0,0,0};
   for(int b:bits){
    if(b){Score nw=best(w,best(add(v,A,0),add(z,A-B,1)));
          Score nz=best(z,best(add(u,A-B,1),add(w,A,0)));w=nw;z=nz;}
    else {Score nu=best(u,best(add(v,A-B,1),add(z,A,0)));
          Score nv=best(v,best(add(u,A,0),add(w,A-B,1)));u=nu;v=nv;}
   }
   M[s]={w,z,u,v}; // W is 2 mod 4: toggle the stored previous-residue bit.
  }
  Result ret={-(1LL<<62),0,0,1,-1};
  for(const auto &c:cycles){
   Result v={0,0,0,(int)c.size(),c.size()==1?c[0]:-1};
   for(int i=0;i<v.len;i++){auto x=M[c[i]][c[(i+1)%v.len]];v.r+=x.r;v.k+=x.k;v.e+=x.e;}
   if(v.r*ret.len>ret.r*v.len||
     (v.r*ret.len==ret.r*v.len&&(v.k*ret.len>ret.k*v.len||
     (v.k*ret.len==ret.k*v.len&&(v.e*ret.len<ret.e*v.len||
     (v.e*ret.len==ret.e*v.len&&v.len<ret.len))))))ret=v;
  }
  cache[key]=ret;return ret;
 };
 if(argc>3){auto r=scan(stoll(argv[2]),stoll(argv[3]));cout<<W<<" "<<F<<" "<<r.r<<" "<<r.k<<" "<<r.e<<" "<<r.len<<" "<<r.state<<"\\n";return 0;}
 vector<Result> H;
 auto hull=[&](auto&& self,Result l,Result r)->void{
  L A=r.e*l.len-l.e*r.len,B=r.k*l.len-l.k*r.len;
  if(A<=0||B<=0){H.push_back(l);return;}
  auto p=scan(A,B);if(p.r*l.len<=(A*l.k-B*l.e)*p.len){H.push_back(l);return;}
  if(p.k*l.len<=l.k*p.len||p.k*r.len>=r.k*p.len)throw runtime_error("bad insertion");
  self(self,l,p);self(self,p,r);
 };
 auto l=scan(1,4*F+1),r=scan(1,0);hull(hull,l,r);H.push_back(r);
 cout<<W<<" "<<F<<" "<<cache.size()<<" "<<H.size()<<"\n";
 for(auto x:H)cout<<x.k<<" "<<x.e<<" "<<x.len<<" "<<x.state<<"\n";
}
