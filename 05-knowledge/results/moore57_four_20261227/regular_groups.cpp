#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <fstream>
#include <set>
#include <string>
using namespace std;
int G[56][56],iv[56],A[224][224],qi[71];
int rankk(int m, string s){
 for(int i=0;i<4*m;i++){
  fill(A[i],A[i]+4*m,0);A[i][i]=64;
 }
 for(int j=1;j<=3;j++)for(int x=0;x<m;x++)A[x][m*j+x]=A[m*j+x][x]=1;
 for(int j=0;j<3;j++)for(int x=0;x<m;x++){
  int a=(j==2?2:1)*m+x,b=(j?3:2)*m+s[x*3+j];A[a][b]=A[b][a]=1;
 }
 int r=0,n=4*m;
 for(int i=0;i<n;i++){
  int j=r;while(j<n&&!A[j][i])j++;if(j==n)continue;
  swap(A[r],A[j]); int t=qi[A[r][i]];
  for(int a=i;a<n;a++)A[r][a]=A[r][a]*t%71;
  for(int j=r+1;j<n;j++)if(A[j][i]){
   int b=71-A[j][i];for(int a=i;a<n;a++)A[j][a]=(A[j][a]+b*A[r][a])%71;
  }
  r++;
 }
 return n-r;
}
// The five order-eight groups in the order stated in REGULAR.md.
int bmul(int type,int x,int y){
 int a=x%4,b=x/4,c=y%4,d=y/4;
 if(type==0)return(x+y)%8;
 if(type==1)return(a+c)%4+(b^d)*4;
 if(type==2)return x^y;
 return (a+(b?4-c:c)+(type==4?2*b*d:0))%4+(b^d)*4;
}
void group(int type,int mask){
 for(int x=0;x<56;x++)for(int y=0;y<56;y++){
  if(type==5){
   int a=x%8,b=x/8,c=y%8,d=y/8;
   for(int j=0;j<b;j++)c=(c<<1)^((c&4)?11:0);
   G[x][y]=(a^c)+8*((b+d)%7);
  }else{
   int a=x%7,b=x/7,c=y%7,d=y/7;
   G[x][y]=(a+(__builtin_parity(mask&b)?7-c:c))%7+7*bmul(type,b,d);
  }
  if(!G[x][y])iv[x]=y;
 }
 for(int x=0;x<56;x++)for(int y=0;y<56;y++)for(int z=0;z<56;z++)assert(G[x][G[y][z]]==G[G[x][y]][z]);
}
// Canonical table for the three right multiplications in one component.
string bfs(int x,int y,int z){
 int g[3]={x,y,z},labs[56],queue[56]={0},s=1;
 fill(labs,labs+56,-1);labs[0]=0;char w[168];
 for(int i=0;i<s;i++)for(int j=0;j<3;j++){
  int r=G[queue[i]][g[j]];
  if(labs[r]==-1){labs[r]=s;queue[s++]=r;}
  w[3*i+j]=labs[r];
 }
 return string(w,3*s);
}
int edge[4][4];
int loop(int a,int b,int c){return G[G[edge[a][b]][edge[b][c]]][edge[c][a]];}
int main(){
 for(int x=1;x<71;x++)for(int y=1;y<71;y++)if(x*y%71==1)qi[x]=y;
 set<string> seen; map<pair<int,int>,int> totals; ofstream f("groupcases");
 for(int type=0;type<=5;type++)for(int mask=0;mask<8;mask++){
  if((type==0&&mask>1)||(type==5&&mask)||(type!=2&&(mask&2)))continue;
  if(type<=2&&!mask)continue;
  group(type,mask);
  for(int x=1;x<56;x++)for(int y=1;y<56;y++)for(int z=1;z<56;z++){
   // Exclude the four triangle returns and three quadrilateral returns.
   if(y==x||z==y||G[x][z]==0||G[x][z]==y)continue;
   string s=bfs(x,y,z);if(seen.count(s))continue;
   edge[1][2]=x;edge[1][3]=y;edge[2][3]=z;
   for(int i=1;i<4;i++)for(int j=1;j<i;j++)edge[i][j]=iv[edge[j][i]];
   array<int,4> p={0,1,2,3};
   do{
    seen.insert(bfs(loop(p[0],p[1],p[2]),loop(p[0],p[1],p[3]),loop(p[0],p[2],p[3])));
   }while(next_permutation(p.begin(),p.end()));
   int m=s.size()/3,k=rankk(m,s);totals[{m,k}]++;
   if(k){
    f<<m<<' '<<k<<' '<<type<<' '<<mask<<' '<<x<<' '<<y<<' '<<z;
    for(int t:s)f<<' '<<t;f<<endl;
   }
  }
  cout<<type<<' '<<mask<<" seen "<<seen.size()<<endl;
 }
 assert(seen.size()==9293);
 for(auto [k,v]:totals)cout<<k.first<<' '<<k.second<<' '<<v<<endl;
}
