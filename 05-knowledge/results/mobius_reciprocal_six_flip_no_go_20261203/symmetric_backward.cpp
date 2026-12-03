#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
int A[15][15],D[15][15],chosen[5]; vector<pair<int,int>> edges;
void flip(int k){auto [i,j]=edges[k];A[i][j]^=1;A[j][i]^=1;}
unsigned long long brute(){
  static unsigned long long f[1<<15][15]; int z[15]={};
  for(int i=0;i<15;i++)for(int j=0;j<15;j++)if(A[i][j])z[j]|=1<<i;
  for(int s=1;s<(1<<15);s++)for(int l=s;l;l&=l-1){
    int j=__builtin_ctz(l),t=s^(1<<j);unsigned long long x=!t;
    for(int y=t&z[j];y;y&=y-1)x+=f[t][__builtin_ctz(y)];
    f[s][j]=x;
  }
  unsigned long long t=0;for(auto x:f[(1<<15)-1])t+=x;return t;
}
int pent(){int r=0;for(int a=0;a<14;a++)if(A[14][a])for(int b=0;b<14;b++)if(A[a][b])for(int c=0;c<14;c++)if(c!=a&&A[b][c])for(int d=0;d<14;d++)if(d!=a&&d!=b&&A[c][d]&&A[d][14])r++;return r;}
int deg(){int r=0;for(int i=0;i<15;i++)r+=A[14][i];return r;}
int P, hits=0; unsigned scanned=0; // scanned = candidates meeting the marked score test
void rec(int k,int limit,int j){if(k==limit){if(deg()!=1)return;scanned++;if(pent()!=P-1||brute()!=713435)return;hits++;printf("HIT pent %d",pent());for(int i=0;i<k;i++)printf(" (%d,%d)",edges[chosen[i]].first,edges[chosen[i]].second);puts("");fflush(stdout);if(pent()==P-1)exit(0);return;}
for(int e=j;e<=int(edges.size())-limit+k;e++){chosen[k]=e;flip(e);rec(k+1,limit,e+1);flip(e);}
}
int main(int argc,char**argv){
const char*s="1110011111111110001111111111";int x=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){D[i][j]=s[x++]-48;D[j][i]=1-D[i][j];}
int id[14]={1,1,1,1,1,1,1,0,2,3,4,5,6,7};for(int i=0;i<14;i++)for(int j=0;j<14;j++){int d=(j-i+7)%7;A[i][j]=id[i]==id[j]?(1<=d&&d<=3):D[id[i]][id[j]];}for(int i=0;i<14;i++){A[i][14]=i!=7;A[14][i]=i==7;}

vector<int> allowed={0,7,8,9,10,11,12,13,14}; if(argc>1)allowed.push_back(atoi(argv[1])); sort(allowed.begin(),allowed.end());for(int i:allowed)for(int j:allowed)if(i<j)edges.push_back({i,j});
printf("direct %llu\n",brute());P=pent();printf("baseline H %llu pent %d\n",brute(),P);if(brute()!=713447)return 2;
for(int k=3;k<=5;k++){rec(0,k,0);printf("done %d scanned %u hits %d\n",k,scanned,hits);fflush(stdout);}
}
