#include <bits/stdc++.h>
using namespace std;
using Q=uint64_t;
const array<array<int,3>,6> T={array<int,3>{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
struct A{int t,j,h,q;Q key;int cost;};
struct State{array<int,4> d;array<int,3> done;};
int run(array<int,6>N){
 vector<State> S[6];map<array<int,4>,int>I[6];Q scale[7]={1};
 for(int t=0;t<6;t++){
  int b=N[t];for(int x=0;x<=b;x++)for(int y=0;y<=b-x;y++)for(int z=0;z<=b-x-y;z++){
   array<int,4>d={x,y,z,b-x-y-z};array<int,3>c{};
   for(int i=0;i<3;i++)for(int j=i+1;j<4;j++)c[T[t][i]]+=d[j];
   I[t][d]=S[t].size();S[t].push_back({d,c});
  }scale[t+1]=scale[t]*S[t].size();
 }
 if(scale[6]>30000000)throw runtime_error("use sparse table for larger inputs");
 vector<int> M(scale[6],-1);
 int pairtype[3][2],paircursor[3][2];
 for(int p=0;p<3;p++){int t0=0;for(int t=0;t<6;t++)for(int j=0;j<2;j++)if(T[t][j]==p&&T[t][j+1]==(p+1)%3){pairtype[p][t0]=t;paircursor[p][t0++]=j;}if(t0!=2)throw runtime_error("types");}
 Q start=0;for(int t=0;t<6;t++)start+=scale[t]*I[t].at({N[t],0,0,0});
 function<int(Q)>go=[&](Q key){
  int & memo=M[key];if(memo>=0)return memo;
  int id[6],placed[3]={},remain=0;
  for(int t=0;t<6;t++){id[t]=key/scale[t]%S[t].size();auto d=S[t][id[t]];for(int j=0;j<3;j++)placed[j]+=d.done[j];remain+=N[t]-d.d[3];}
  if(!remain)return memo=0;
  int best=INT_MAX;
  auto advance=[&](int t,int j,int h,int q){
    auto d=S[t][id[t]].d;d[j]-=q;d[j+h]+=q;
    return (int64_t)scale[t]*(I[t].at(d)-id[t]);
  };
  for(int t=0;t<6;t++)for(int j=0;j<3;j++)if(S[t][id[t]].d[j]>0)
    best=min(best,placed[(T[t][j]+2)%3]+go(key+advance(t,j,1,1)));
  for(int p=0;p<3;p++){
   int a=pairtype[p][0],b=pairtype[p][1],j=paircursor[p][0],k=paircursor[p][1],tar=placed[(p+2)%3]+placed[p]+1;
   for(int u=0;u<=S[a][id[a]].d[j];u++)for(int v=0;v<=S[b][id[b]].d[k];v++)if(u+v>=2)
      best=min(best,(u+v)*tar+go(key+advance(a,j,2,u)+advance(b,k,2,v)));
  }
  return memo=best;
 };
 return go(start);
}

int samecheck(){
 for(int m=1;m<=6;m++){
  int best=7;
  for(int w=0;w<64;w++){
   auto c=[&](int p,int u,int v){return u==v?((m>>p)&1):((w>>(2*p+u))&1);};bool good=true;
   for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int d=0;d<2;d++){
    int s=c(0,a,b)+c(1,a,d)+c(2,b,d);
    if(s==0||s==3)good=false;
   }
   if(good)best=min(best,__builtin_popcount((unsigned)w));
  }
  if(best!=2)throw runtime_error("equal-type pair");
 }
 return 0;
}

int main(int argc,char**argv){
 samecheck();
 if(argc==7){array<int,6>N;for(int t=0;t<6;t++)N[t]=atoi(argv[t+1]);cout<<run(N)<<"\n";return 0;}
 int checks=0;
 for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++)if(a+b+c+d<=8){
  int m=a+b+c+d;int want=m*m+d+min({a*c,b*c,a*b+a*d,a*b+b*d});
  int v=run({0,a,c,0,d,b});if(v!=want){cerr<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<v<<" "<<want<<"\n";return 1;}checks++;
 }
 cout<<"single-double formula checked "<<checks<<" times\n";
 for(int k:{1,2}){int v=run({k,k,k,k,k,k});if(v!=38*k*k+3*k)throw runtime_error("balanced");cout<<"all six types with multiplicity "<<k<<": "<<v<<"\n";}
}
