#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace std;
uint64_t seen[61][20], multi[61][20], full[20], nodes, maxNodes, hist[61];
int pp[20],np,L[61][61],R[61][61],pos[61][62],H,K,D;
char words[61][62],firstHit[61][62];
bool append(int t,int g,bool left){
 int d=t+1, *src=left?L[t]:R[t],*dst=left?L[d]:R[d];
 dst[0]=g;
 for(int i=0;i<=t;i++)dst[i+1]=abs(dst[i]-src[i]);
 if(d>=4&&(dst[d]<=1||(left&&dst[t]>=2)))return false;
 int step=g+1, last=pos[t][t+1]+step;
 bool built=false;
 auto build=[&](){
   if(left){pos[d][0]=0;for(int i=0;i<=t+1;i++)pos[d][i+1]=pos[t][i]+step;}
   else {memcpy(pos[d],pos[t],(t+2)*sizeof(int));pos[d][t+2]=last;}
   built=true;
 };
 uint64_t permitted=(1ULL<<(d+2))-1;
 for(int j=0;j<np;j++){const int p=pp[j];
  uint64_t s=seen[t][j],m=multi[t][j],bit;
  if(left){int h=step%p; if(h){s=((s<<h)|(s>>(p-h)))&full[j];m=((m<<h)|(m>>(p-h)))&full[j];}bit=1;}
  else bit=1ULL<<(last%p);
  m|=s&bit;s|=bit;
  if(s==full[j]){
   if(m==s)return false;
   if(!built)build();
   for(uint64_t f=permitted;f;f&=f-1){int i=__builtin_ctzll(f);if((m>>(pos[d][i]%p))&1)permitted&=~(1ULL<<i);}
   if(!permitted)return false;
  }
  seen[d][j]=s;multi[d][j]=m;
 }
 if(!built)build();
 memcpy(left?R[d]:L[d],left?R[t]:L[t],(t+1)*sizeof(int));
 (left?R[d]:L[d])[d]=dst[d];
 return true;
}
void dfs(int t,int h){
 if(nodes>=maxNodes)return;
 ++nodes;if(!(nodes%10000000))fprintf(stderr,"nodes=%llu\n",(unsigned long long)nodes);
 if(++hist[t]==1){memcpy(firstHit[t],words[t],t+1);if(t>=39)fprintf(stderr,"first depth %d %s\n",t,firstHit[t]);}
 if(t==D)return;
 static const int order[]={4,0,3,2,1,6,5,7,8,9};
 for(int g:order)if(g<=H&&h+(g>=4)<=K)
 for(int side=0;side<2;side++){
  if(side&&t<4)continue;
  if(append(t,g,side)){
   memcpy(words[t+1]+side,words[t],t+1);
   words[t+1][side?0:t+1]='0'+g;
   dfs(t+1,h+(g>=4));
   if(nodes>=maxNodes)return;
  }
 }
}
int main(int argc,char**argv){
 H=atoi(argv[1]);K=atoi(argv[2]);D=atoi(argv[3]);maxNodes=strtoull(argv[4],nullptr,10);
 assert(H<=9&&D<=59);
 for(int q=3;q<=D+2;q+=2){bool p=true;for(int j=3;j*j<=q;j+=2)if(q%j==0)p=false;if(p){pp[np]=q;full[np++]=(1ULL<<q)-1;}}
 for(int g=0;g<=H;g++){
  if((g>=4)>K||nodes>=maxNodes)continue;
  pos[0][0]=0;pos[0][1]=g+1;L[0][0]=R[0][0]=g;words[0][0]='0'+g;
  for(int j=0;j<np;j++){seen[0][j]=1|(1ULL<<((g+1)%pp[j]));multi[0][j]=(seen[0][j]==1);}
  dfs(0,g>=4);
 }
 printf("H=%d K=%d D=%d nodes=%llu complete=%d\n",H,K,D,(unsigned long long)nodes,nodes<maxNodes);
 for(int d=0;d<=D;d++)printf("%d %llu %s\n",d,(unsigned long long)hist[d],firstHit[d]);
}
