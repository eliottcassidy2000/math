#include <bits/stdc++.h>
using namespace std;
const uint32_t full=~uint32_t(0);
int dx(int x){x=(x%65+65)%65;return min(x,65-x);}
uint32_t bit(int x){return uint32_t(1)<<(dx(x)-1);}
int main(){
 unordered_map<uint32_t,array<int,5>> mp;
 for(int a=1;a<65;a++)for(int b=a+1;b<65;b++)for(int c=b+1;c<65;c++)for(int d=c+1;d<65;d++){
  array<int,5> xs{0,a,b,c,d};uint32_t mask=0;bool good=true;
  for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
   auto v=bit(xs[j]-xs[i]);if(mask&v){good=false;break;}mask|=v;
  }
  if(good)mp.emplace(mask,xs);
 }
 cout<<mp.size()<<" support shapes"<<endl;
 for(int s=1;s<=32;s++){
  uint32_t f=full^(bit(s)|bit(2*s));vector<uint32_t> cand;
  for(auto [m,x]:mp)if((m&f)==m)cand.push_back(m);
  long long total=0;
  for(int i=0;i<(int)cand.size();i++)for(int j=i+1;j<(int)cand.size();j++){
   auto x=cand[i],y=cand[j];if(x&y)continue;auto z=f^x^y;
   if(z>max(x,y)&&mp.count(z)){
    cout<<"witness "<<s<<" ";
    for(auto m:{x,y,z}){for(int a:mp[m])cout<<a<<",";cout<<" ";}
    cout<<endl;
   total++;}
  }
  cout<<s<<" "<<cand.size()<<" "<<total<<endl;
 }
}
