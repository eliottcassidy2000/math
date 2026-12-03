#include <bits/stdc++.h>
using namespace std;
using I=__int128_t;
I O(I a){return a*(2*a*a+1)/3;}
I G(I a){return O(a)-O(a-1);}
string dec(I x){if(!x)return "0";string r;while(x){r+='0'+x%10;x/=10;}reverse(r.begin(),r.end());return r;}
template<class P> I last(P pred){I l=0,r=1;while(pred(r))r*=2;while(r-l>1){I m=(r+l)/2;if(pred(m))l=m;else r=m;}return l;}
I ind(I N){return last([&](I a){return O(a)<=N;});}
I endpoint(I L,I C){auto a=last([&](I a){return G(a+1)-1<=L&&G(a)+C<=L;});cout<<"A="<<dec(a)<<"; limit="<<dec(O(a+1)-1)<<"\n";return O(a+1)-1;}
int main(int ac,char**av){
 if(ac!=2)return 2;
 const I L=1000000000000LL,seed5=1000000000;
 ifstream in(av[1]);string ln,l2;getline(in,ln);getline(in,l2);
 if(l2!="o 1000000000000 4 46431 65285683")throw logic_error("wrong 4-layer seed header");
 vector<int>E;int z;while(in>>z)E.push_back(z);
 if(!in.eof()||E.size()!=46431||E.front()<1||E.back()!=65285683||
    adjacent_find(E.begin(),E.end(),greater_equal<int>())!=E.end())throw logic_error("bad hole list");
 const int C=E.back();vector<bool> bit(C+1);for(auto x:E)bit[x]=1;
 auto bad=[&](long long x){return x<=C&&bit[x];};
 long long tested=0;array<long long,4> bins{};vector<pair<long long,int>> fourth;
 for(long long a=ind(seed5+1);G(a)<=C;++a){
  const long long gap=G(a+1),base=O(a);
  for(int r:E){if(r>=gap)break;if(base+r<=seed5)continue;tested++;
   int j=1;for(;j<=3;j++){
     const long long q=r+base-O(a-j);if(q<0||q>L)throw logic_error("residual outside seed");
     if(!bad(q))break;
   }
   if(j>3)throw logic_error("all branches blocked");
   bins[j]++;if(j==3)fourth.push_back({a,r});
  }
 }
 if(tested!=210798508||bins!=array<long long,4>{0,210777655,20851,2}
    ||fourth!=vector<pair<long long,int>>{{1269,1043816},{1512,582957}})
     throw logic_error("unexpected hole intersections");
 cout<<"tested="<<tested<<" predecessor= "<<bins[1]<<","<<bins[2]<<","<<bins[3]<<"\n";
 for(auto [a,r]:fourth)cout<<"fourth-choice target="<<dec(O(a)+r)<<"\n";
 const I L5=endpoint(L,C);
 if(G(ind(L5+1))<=11579)throw logic_error("gap too short for six");
 const I L6=endpoint(L5,11579);
 if(G(ind(L6+1))<=309)throw logic_error("gap too short for seven");
 const I L7=endpoint(L6,309);
 if(dec(L7)!="33009389964352340170898560733653163468")throw logic_error("unexpected endpoint");
}