// Split-envelope verifier adapted from the earlier binary-tail checker.
// Usage: ./split_toll inclusive_prime_bound bank_size (9, 11 or 18) [extra_depth extra_column]... .
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <inttypes.h>

#define B 31
#define MAXFIX 128
typedef uint64_t U;
struct Fix {int r,j;} fix[MAXFIX];int nf=0;
int dirty(int r,int j,int v){
 if(v<=B)return v;
 for(int i=0;i<nf;i++)if(fix[i].r==r&&fix[i].j==j)return v;
 return v&B;
}
static int b(U *p,int j){ return (int)((p[j>>6]>>(j&63))&1); }
static void put(U*p,int j){p[j>>6]|=UINT64_C(1)<<(j&63);}
static U shr(U*a,int w){return(a[w]>>1)|(a[w+1]<<63);}
int main(int argc,char**argv){
 if(argc<3 || argc%2==0 || argc>3+2*(MAXFIX-15))return 2;
 int N=atoi(argv[1]), N0=N;if(N<5||N>100000000)return 2;

 unsigned char *z=calloc(N+1,1);
 int *p=malloc((N/2+1)*sizeof(int)),n=0;
 for(int j=3;j*j<=N;j+=2)if(!z[j])for(int k=j*j;k<=N;k+=2*j)z[k]=1;
 for(int j=3;j<=N;j+=2)if(!z[j])p[n++]=j;
 free(z);n--;if(n<=0)return 2;
 int *g=malloc(n*sizeof(int)),*f=malloc(n*sizeof(int)),*raw=malloc(n*sizeof(int));
 for(int i=0;i<n;i++)raw[i]=f[i]=g[i]=(p[i+1]-p[i])/2-1;
 int r=0,L=n, hmax=0,hit=-1,score=0;

 int window=atoi(argv[2]),groups=window==11?3:4;
 if(window!=9&&window!=11&&window!=18)return 2;
 struct Fix core[]={{3,77276},{3,77275},{3,96682},{3,96683},{1,112703},{31,224639},{31,224642},{31,224640},{31,224638},{31,224643},{31,224644},{31,224645},{31,224633},{31,224650}};
 struct Fix optional[4][3]={{{3,152064},{4,152065}},
   {{7,209984},{8,209983},{11,209984}},{{1,218231},{0,218232}},
   {{31,224640},{30,224641},{15,224649}}};
 if(window==18){optional[3][0]=(struct Fix){31,224651};optional[3][1]=(struct Fix){29,224653};optional[3][2]=(struct Fix){27,224655};}
 int ranks[]={2,3,2,3};
 int R=32;
 int *all=malloc(n*sizeof(int));
 int previous=0;
 for(int group=-1;group<groups;group++){
  int low=n,high=-1;
  if(group>=0){
   for(int a=0;a<ranks[group];a++){
    struct Fix t=optional[group][a];int l=t.j-(R-t.r);
    if(l<low)low=l;
    if(t.j>high)high=t.j;
   }
   if(low<=previous||high>=n-R)return 3;
   previous=high;
  }
  for(int a=0;a<(group<0?1:ranks[group]);a++){
   memcpy(f,raw,n*sizeof(int));memcpy(g,raw,n*sizeof(int));
   memcpy(fix,core,sizeof core);nf=window==9?5:window==11?8:14;
   for(int i=3;i<argc;i+=2){
    int row=atoi(argv[i]),col=atoi(argv[i+1]);
    if(row<0 || row>=R || col<0 || col>=n-row)return 3;
    fix[nf++]=(struct Fix){row,col};
   }
   if(group>=0)fix[nf++]=optional[group][a];
   for(int d=0;d<R;d++){
    if(f[0]>1){printf("FAIL-EARLY %d %d\n",p[d+1],f[0]);return 0;}
    for(int i=0;i<n-d-1;i++){
     int x=g[i],y=g[i+1],v=f[i]-dirty(d,i+1,y),w=f[i+1]-dirty(d,i,x);
     g[i]=abs(y-x);f[i]=v>w?v:w;
    }
   }
   if(group<0)memcpy(all,f,(n-R)*sizeof(int));
   else for(int j=low;j<=high;j++)if(!a||f[j]>all[j])all[j]=f[j];
  }
 }
 memcpy(f,all,(n-R)*sizeof(int));free(all);r=R;L=n-R;nf=0;
 while(L>0){
  if(f[0]>1){hit=r;score=f[0];break;}
  int mg=0,h=0;
  for(int i=0;i<L-1;i++){
   int a=g[i],b=g[i+1],v=f[i]-dirty(r,i+1,b),w=f[i+1]-dirty(r,i,a);
   int x=abs(b-a),y=v>w?v:w;
   f[i]=y;g[i]=x;
   if(mg<x)mg=x;
   if(h<(y-x)/2)h=(y-x)/2;
  }
  L--;r++;
  if(mg<=1){hmax=h;break;}
 }
 int fastStart=r;
 if(hit<0&&L>0&&hmax>0){
  int W=(L+63)/64+1,H=hmax+2;
  U *data=calloc((size_t)W*H,sizeof(U));
  U **A=malloc(H*sizeof(U*));
  for(int j=0;j<H;j++)A[j]=data+(size_t)j*W;
  for(int i=0;i<L;i++){
   if(g[i])put(A[0],i);
   int h=(f[i]-g[i])/2;
   for(int j=1;j<=h;j++)put(A[j],i);
  }
  for(;L>0;L--,r++){
   if(A[1][0]&1){
    hit=r;int h=1;while(A[h+1][0]&1)h++;score=b(A[0],0)+2*h;break;
   }
   int m=L-1,s=(m+63)/64;U any=0;
   for(int w=0;w<s;w++){
    U *g=A[0],x=g[w],y=shr(g,w),l=~x&y,k=x&~y;g[w]=x^y;
    if((A[1][w]|A[1][w+1])==0)continue;
    for(int j=1;j<=hmax;j++){
     U *R=A[j],*S=A[j+1];
     U u=R[w],v=shr(R,w),a=S[w],b=shr(S,w);
     R[w]=(u&~l)|(a&l)|(v&~k)|(b&k);
    }
    if(w+1<s||m%64==0)any|=A[1][w];else any|=A[1][w]&((UINT64_C(1)<<(m%64))-1);
   }
   if(!any)break;
  }
  free(data);free(A);
 }
 if(hit<0){
  printf("CERT %d %d %d %d %d\n",N0,p[n],fastStart,hmax,r);
  return 0;
 }
 printf("FAMILY-FAIL %d %d %d %d %d\n",p[hit+1],hit,score,fastStart,hmax);return 0;
}
