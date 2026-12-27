#include <array>
#include <iostream>
#include <vector>
#include <cassert>
#include <algorithm>
#include <numeric>
using namespace std;
constexpr int q=71,N=224,M0=56;
int m,n;
int mod(int x){return ((x%q)+q)%q;}
int P[4][4][M0],V[N][N],A[N][N],B[N][6],Q[6][6],cols[6],k;
int invs[q],root[q],tr[M0][6][6],a[6],z[4][M0];
long long hits,orb,hist;
// The pair-sum test uses all 56 slots even for a disconnected cover.
bool survives(int X[4][56]){
 for(int l=1;l<=3;l++){
  int H[2][q]{};
  int u=0,v=l;
  for(int h=0;h<2;h++){
   if(h){u=l==1?2:1;v=6-l-u;}
   for(int x=0;x<56;x++){
    int s=X[u][x];
    for(int y=0;y<56;y++) H[h][(s+X[v][y])%q]++;
    int t=x%m,off=x-t;
    H[h][(s+X[v][off+P[u][v][t]])%q]--;
    for(int w=0;w<4;w++) if(w!=u&&w!=v)
     H[h][(s+X[v][off+P[w][v][P[u][w][t]]])%q]--;
   }
  }
  for(int x=0;x<q;x++) if(H[0][x]!=H[1][(q-x)%q]) return false;
 }
 return true;
}
struct packet {
 int z[4][28],M[4][13],R[4][13],Q;
};
vector<packet> bank;
int powers[q][13],binom[13][13],scales[q][q];
void pack(int val){
 ++hits;
 // Lexicographically least projective translate
 for(int t=1;t<m;t++){
  int lead=0;
  for(int i=0;i<k;i++){
   int val=0;for(int j=0;j<k;j++)val+=tr[t][i][j]*a[j];
   val%=q;
   if(!lead&&val)lead=invs[val];
   val=val*lead%q;
   if(val<a[i])return;
   if(val>a[i])break;
  }
 }
 ++orb;
 for(int i=0;i<n;i++){
  int v=0;for(int j=0;j<k;j++)v+=B[i][j]*a[j];
  z[i/m][i%m]=v%q;
 }

 if(m==56){hist+=survives(z);return;}
 // One 28-sheet component. R holds the pure terms and deleted-route corrections.
 packet w{};
 w.Q=val;
 for(int i=0;i<4;i++)for(int x=0;x<m;x++){
  w.z[i][x]=z[i][x];
  for(int k=0;k<=12;k++)w.M[i][k]+=powers[z[i][x]][k];
 }
 for(int i=0;i<4;i++)for(int k=1;k<=12;k++){
  w.M[i][k]%=q;if(k%2)assert(w.M[i][k]==0);
 }
 for(int l=1;l<=3;l++){
  int u=0,v=l;
  for(int h=0;h<2;h++){
   if(h){u=l==1?2:1;v=6-l-u;}
   for(int x=0;x<m;x++){
    int y=z[u][x];
    auto reduce=[&](int t){
     for(int r=4;r<=12;r+=2)w.R[l][r]+=(2*h-1)*powers[(y+z[v][t])%q][r];
    };
    reduce(P[u][v][x]);
    for(int j=0;j<4;j++)if(j!=u&&j!=v)reduce(P[j][v][P[u][j][x]]);
   }
   for(int r=4;r<=12;r+=2)w.R[l][r]+=(1-2*h)*56*(w.M[u][r]+w.M[v][r]);
  }
  for(int r=4;r<=12;r+=2)w.R[l][r]=mod(w.R[l][r]);
 }
 bank.push_back(w);
}
long long tries,pass[13];
bool combine(const packet& A,const packet& B,int scale){
 tries++;
 int T[4][13];
 for(int r=2;r<=12;r+=2){
  for(int i=0;i<4;i++)T[i][r]=(A.M[i][r]+powers[scale][r]*B.M[i][r])%q;
  if(r==2)continue;
  for(int l=1;l<=3;l++){
   int u=l==1?2:1,v=6-l-u;
   int test=A.R[l][r]+powers[scale][r]*B.R[l][r];
   for(int k=2;k<r;k+=2)
    test+=binom[r][k]*(T[0][k]*T[l][r-k]-T[u][k]*T[v][r-k]);
   if(test%q)return false;
  }
  pass[r]++;
 }
 // Test remaining exact histograms on 56 slots. For a single nonzero component
 // the second packet has all zero slots, so it still contributes to complete pairs.
 int xz[4][56];
 for(int i=0;i<4;i++)for(int x=0;x<m;x++){xz[i][x]=A.z[i][x];xz[i][x+m]=B.z[i][x]*scale%q;}
 return survives(xz);
}
// Combine two packets, with a possible zero second packet.
void test(){
 tries=0;fill(pass,pass+13,0);
 packet zero{};
 for(auto &w:bank)if(!w.Q&&combine(w,zero,1))hist++;
 for(auto &w:bank)for(auto &v:bank){
  if(!w.Q&&!v.Q){
   for(int scale=1;scale<=35;scale++)
    if(combine(w,v,scale))hist++;
  }else{
   int scale=scales[w.Q][v.Q];
   if(scale>0&&combine(w,v,scale))hist++;
  }
 }
 cout<<"tries "<<tries;
 for(int r=4;r<=12;r+=2)cout<<" M"<<r<<" "<<pass[r];
 cout<<"\n";
}
// Projective lines, normalized at the first nonzero coordinate. For one
// connected chart solve the lift equation directly for the final entry.
void run(int pos,int val,bool nonzero){
 if(pos==k){if(nonzero)pack(val);return;}
 if(m==56&&pos==k-1){
  int b=0;for(int i=0;i<pos;i++)b+=2*Q[i][pos]*a[i]; b%=q;
  int c=Q[pos][pos];
  if(!nonzero){if(c==0){a[pos]=1;pack(0);}return;}
  if(c){
   int d=root[mod(b*b-4*c*val)];
   if(d<0)return;
   a[pos]=mod((d-b)*invs[2*c%q]);pack(0);
   if(d){a[pos]=mod((-b-d)*invs[2*c%q]);pack(0);}
  }else if(b){a[pos]=mod(-val*invs[b]);pack(0);}
  else if(!val)for(a[pos]=0;a[pos]<q;a[pos]++)pack(0);
  return;
 }
 int b=0;for(int i=0;i<pos;i++)b+=2*Q[i][pos]*a[i]; b%=q;
 for(int x=0;x<(nonzero?q:2);x++){
  a[pos]=x;
  run(pos+1,(val+x*(b+Q[pos][pos]*x))%q,nonzero||x);
 }
}
int act[56][56];
void small(){
 int right[56][3];
 for(int i=0;i<m;i++)for(int j=0;j<3;j++)cin>>right[i][j];
 if(k==8)return;
 for(int i=0;i<m;i++){
  for(int j=1;j<4;j++)P[0][j][i]=P[j][0][i]=i;
  for(int e=0;e<3;e++){
   int a=e==2?2:1,b=e?3:2;
   P[a][b][i]=right[i][e]; P[b][a][right[i][e]]=i;
  }
 }
 // Reconstruct left multiplication from the right Cayley table in BFS order.
 for(int t=0;t<m;t++){
  fill(act[t],act[t]+m,-1);act[t][0]=t;
  for(int x=0;x<m;x++)for(int j=0;j<3;j++){
   assert(act[t][x]>=0);
   int& y=act[t][right[x][j]];
   int u=right[act[t][x]][j];assert(y==-1||y==u);y=u;
  }
 }
 for(int i=0;i<n;i++){
  fill(V[i],V[i]+n,0);V[i][i]=q-7;
  for(int j=0;j<4;j++)if(i/m!=j)V[i][m*j+P[i/m][j][i%m]]=1;
  copy(V[i],V[i]+n,A[i]);
 }
 // RREF gives the free coordinates and the column basis B.
 int r=0,t=0,piv[N];
 for(int i=0;i<n;i++){
  int j=r;while(j<n&&!A[j][i])++j;
  if(j==n){assert(t<6);cols[t++]=i;continue;}
  swap(A[r],A[j]); int s=invs[A[r][i]];
  for(int a=0;a<n;a++)A[r][a]=A[r][a]*s%q;
  for(int x=0;x<n;x++)if(x!=r&&A[x][i]){
   s=q-A[x][i];for(int y=0;y<n;y++)A[x][y]=(A[x][y]+s*A[r][y])%q;
  }
  piv[r++]=i;
 }
 assert(t==k);for(int i=0;i<n;i++)fill(B[i],B[i]+k,0);
 for(int i=0;i<k;i++){
  B[cols[i]][i]=1;
  for(int j=0;j<r;j++)B[piv[j]][i]=mod(-A[j][cols[i]]);
 }
 // The lift obstruction Q=B^t(D-7I)B/71 mod 71, using integer lifts.
 for(int i=0;i<k;i++)for(int j=0;j<k;j++){
  int v=0;
  for(int x=0;x<n;x++){
   int D=-7*B[x][j];
   for(int y=0;y<4;y++)if(y!=x/m)D+=B[m*y+P[x/m][y][x%m]][j];
   assert(D%q==0);v+=B[x][i]*(D/q);
  }
  Q[i][j]=mod(v);
 }
 for(int t=0;t<m;t++)for(int i=0;i<k;i++)for(int j=0;j<k;j++)
  tr[t][i][j]=B[(cols[i]/m)*m+act[t][cols[i]%m]][j];
 if(m==28){
  // Relative scalar may be taken up to sign only if a translation
  // really is minus the identity on the entire kernel.
  bool found=false;
  for(int t=0;t<m;t++){
   bool neg=true;
   for(int i=0;i<k;i++)for(int j=0;j<k;j++)neg&=tr[t][i][j]==(i==j?q-1:0);
   found|=neg;
  }
  assert(found);
 }
 hits=orb=hist=0;bank.clear();
 run(0,0,false);
 if(m==28)test();

 cout<<"hits "<<hits<<" orbits "<<orb<<" survivors "<<hist<<endl;assert(hist==0);
}
int main(){
 for(int i=1;i<q;i++)for(int j=1;j<q;j++)if(i*j%q==1)invs[i]=j;
 fill(root,root+q,-1);for(int i=0;i<q;i++)root[i*i%q]=i;
 for(int i=0;i<q;i++){
  powers[i][0]=1;for(int r=1;r<=12;r++)powers[i][r]=powers[i][r-1]*i%q;
  for(int j=0;j<q;j++)for(int t=1;t<=35;t++)if((i+j*t*t)%q==0)scales[i][j]=t;
 }
 for(int i=0;i<=12;i++){binom[i][0]=1;for(int j=1;j<=i;j++)binom[i][j]=binom[i-1][j-1]+binom[i-1][j];}

 int type,mask,x,y,z,count=0;
 while(cin>>m>>k>>type>>mask>>x>>y>>z){
  n=4*m;assert(m==56||m==28);
  if(k==8)assert(m==56&&type==0&&mask==1&&x==7&&y==36&&z==9);
  else assert(k<=6);
  cout<<m<<" "<<k<<" "<<type<<" "<<mask<<" "<<x<<" "<<y<<" "<<z<<endl;
  small();count++;
 }
 assert(count==18);
}
