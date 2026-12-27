#include <iostream>
#include <vector>
#include <algorithm>
#include <array>
#include <cassert>
using namespace std;
constexpr int q=71;
int qq(int n){return (n%q+q)%q;}
int inv[q],D[4][4],P[4][4][56],B[224][8],Q[8][8];
int mul(int a,int b){
 return (a%7+(a/7%2?7-b%7:b%7))%7+7*((a/7+b/7)%8);
}
void basis(int w,int r){
 int A[32][32]{},powers[7]={1};
 for(int i=1;i<7;i++)powers[i]=powers[i-1]*r%q;
 assert(powers[6]*r%q==1);
 for(int i=0;i<4;i++)for(int b=0;b<8;b++){
  A[i*8+b][i*8+b]=q-7;
  for(int j=0;j<4;j++)if(i!=j){
   int y=P[i][j][b*7];A[i*8+b][j*8+y/7]=powers[y%7];
  }
 }
 int h=0,piv[32],freecol[32],t=0;
 for(int i=0;i<32;i++){
  int j=h;while(j<32&&!A[j][i])j++;
  if(j==32){freecol[t++]=i;continue;}
  swap(A[j],A[h]);int f=inv[A[h][i]];
  for(auto &a:A[h])a=a*f%q;
  for(int u=0;u<32;u++)if(u!=h&&A[u][i]){
   f=q-A[u][i];for(int v=0;v<32;v++)A[u][v]=(A[u][v]+f*A[h][v])%q;
  }
  piv[h++]=i;
 }
 assert(t==2);
 for(int k=0;k<2;k++){
  int z[32]{};z[freecol[k]]=1;
  for(int i=0;i<h;i++)z[piv[i]]=qq(-A[i][freecol[k]]);
  for(int x=0;x<224;x++)B[x][2*w+k]=z[x/7]*powers[x%7]%q;
 }
}
using Form=array<int,8>;
vector<Form> lists[3][2];
void setup(){
 for(int i=1;i<q;i++)for(int j=1;j<q;j++)if(i*j%q==1)inv[i]=j;
 D[1][2]=7;D[1][3]=36;D[2][3]=9;
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
  int d=0;while(mul(D[i][j],d))d++;D[j][i]=d;
 }
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int x=0;x<56;x++)P[i][j][x]=mul(x,D[i][j]);
 basis(0,20);basis(1,inv[20]);basis(2,48);basis(3,inv[48]);
 for(int i=0;i<8;i++)for(int j=0;j<8;j++){
  int sum=0;
  for(int x=0;x<224;x++){
   int v=-7*B[x][j];
   for(int l=0;l<4;l++)if(l!=x/56)v+=B[56*l+P[x/56][l][x%56]][j];
   assert(v%q==0);sum+=B[x][i]*(v/q);
  }
  Q[i][j]=qq(sum);
  if(i/2!=(j/2^1))assert(!Q[i][j]);
 }
 for(int l=1;l<=3;l++)for(int h=0;h<2;h++){
  int u=h?(l==1?2:1):0,v=h?6-l-u:l;
  for(int x=0;x<56;x++)for(int y=0;y<56;y++){
   bool skip=P[u][v][x]==y;
   for(int w=0;w<4;w++)if(w!=u&&w!=v)skip|=P[w][v][P[u][w][x]]==y;
   if(skip)continue;
   Form f;for(int i=0;i<8;i++)f[i]=(B[56*u+x][i]+B[56*v+y][i])%q;
   lists[l-1][h].push_back(f);
  }
  assert(lists[l-1][h].size()==2968);
 }
}
int v[73][2],R[73][73][2],S[73][73][2],U[2][2][2][2],quad[2][73][73];
void forms(){
 // Describe each of the three fourth moment differences exactly.
 for(int i=1;i<=71;i++){v[i][0]=1;v[i][1]=i-1;}
 v[72][1]=1;
 for(int w=0;w<2;w++)for(int a=1;a<=72;a++)for(int b=1;b<=72;b++)
  for(int i=0;i<2;i++)for(int j=0;j<2;j++){
   int &x=quad[w][a][b];
   x=(x+v[a][i]*v[b][j]*Q[4*w+i][4*w+2+j])%q;
  }
 for(int i=0;i<8;i++)for(int j=i;j<8;j++)for(int k=j;k<8;k++)for(int l=k;l<8;l++){
  int mult=1;array<int,4> p={i,j,k,l};
  while(next_permutation(p.begin(),p.end()))mult++;
  for(int m=0;m<3;m++){
   long long sum=0;
   for(int h=0;h<2;h++)for(auto &x:lists[m][h])
    sum+=(1-2*h)*x[i]*x[j]*x[k]*x[l];
   int f=qq((sum%q)*mult);
   if(!f)continue;
   if(m==1){
    assert(i/2==0&&j/2==1&&k/2==2&&l/2==3);
    U[i%2][j%2][k%2][l%2]=f;
   }else{
    assert((k/2==0&&l/2==3)||(i/2==1&&k/2==1&&l/2==2));
    for(int a=1;a<=72;a++)for(int b=1;b<=72;b++){
     int &r=k/2==0?R[a][b][m/2]:S[a][b][m/2];
     r=(r+f*v[a][i%2]*v[a][j%2]%q*v[a][k%2]*v[b][l%2])%q;
    }
   }
  }
 }
 for(int a=1;a<=72;a++)for(int b=1;b<=72;b++){
  assert(R[a][b][0]||R[a][b][1]);assert(S[a][b][0]||S[a][b][1]);
 }
}
long long combos,hist;
void test(int a,int b,int c,int d,int sa,int sb,int sc,int sd){
 combos++;
 int z[8];
 for(int j=0;j<2;j++){
  z[j]=sa*v[a][j]%q;z[2+j]=sb*v[b][j]%q;
  z[4+j]=sc*v[c][j]%q;z[6+j]=sd*v[d][j]%q;
 }
 for(int m=0;m<3;m++){
  int H[2][q]{};
  for(int h=0;h<2;h++)for(auto &x:lists[m][h]){
   int e=0;for(int j=0;j<8;j++)e+=z[j]*x[j];
   H[h][e%q]++;
  }
  for(int x=0;x<q;x++)if(H[0][x]!=H[1][(q-x)%q])return;
 }
 hist++;
}
int main(){
 setup();forms();
 // Distinct nonzero weights restrict the ratio of the first two active
 // scalars to one representative modulo the order-seven labels.
 bool seen[q]{};vector<int> scales;
 for(int x=1;x<q;x++)if(!seen[x]){
  scales.push_back(x);
  int y=x;for(int i=0;i<7;i++){seen[y]=true;y=y*20%q;}
 }
 assert(scales.size()==10);
 int tally[5]{};
 for(int a=0;a<=72;a++)for(int b=0;b<=72;b++)for(int c=0;c<=72;c++)for(int d=0;d<=72;d++){
  int w=(a>0)+(b>0)+(c>0)+(d>0);
  if(!w)continue;
  int r=quad[0][a][b],s=quad[1][c][d];
  if(bool(r)!=bool(s))continue;
  auto x=R[a][d],y=S[b][c];
  if(bool(x[0]||x[1])!=bool(y[0]||y[1]))continue;
  if((x[0]*y[1]-x[1]*y[0])%q)continue;
  if(w==4){
   int u=0;
   for(int i=0;i<2;i++)for(int j=0;j<2;j++)for(int k=0;k<2;k++)for(int l=0;l<2;l++)
    u+=U[i][j][k][l]*v[a][i]*v[b][j]%q*v[c][k]*v[d][l];
   if(u%q)continue;
   tally[w]++;
   int z=x[0]?0:1,t=qq(-y[z]*inv[x[z]]);
   assert(t);
   for(int sb:scales)for(int sc=1;sc<q;sc++){
    int sd=t*sb*sb%q*sb*sc%q;
    if((r*sb+s*sc*sd)%q==0)test(a,b,c,d,1,sb,sc,sd);
   }
  }else{
   assert(w<=2);tally[w]++;
   for(int t:scales){
    test(a,b,c,d,1,a?t:1,(a||b)?t:1,t);
    if(w==1)break;
   }
  }
 }
 for(int i=1;i<=4;i++)cout<<tally[i]<<" ";
 cout<<"tested "<<combos<<" survivors "<<hist<<endl;
 assert(hist==0);
}
