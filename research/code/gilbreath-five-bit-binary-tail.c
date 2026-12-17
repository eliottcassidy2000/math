#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <inttypes.h>

#define B 31
#define STEP 512
#define MAXFIX 128
typedef uint64_t U;
struct Fix {int r,j;} fix[MAXFIX];int nf=0;
int dirty(int r,int j,int v){
 if(v<=B)return v;
 for(int i=0;i<nf;i++)if(fix[i].r==r&&fix[i].j==j)return v;
 return v&B;
}
typedef struct {U *v;int d;} Snap;
static int b(U *p,int j){ return (int)((p[j>>6]>>(j&63))&1); }
static void put(U*p,int j){p[j>>6]|=UINT64_C(1)<<(j&63);}
static U shr(U*a,int w){return(a[w]>>1)|(a[w+1]<<63);}
int main(int argc,char**argv){
 if(argc<2||argc%2!=0||argc>2+2*MAXFIX)return 2;
 int N=atoi(argv[1]), N0=N;if(N<5||N>100000000)return 2;
 for(int i=2;i<argc;i+=2)fix[nf++]=(struct Fix){atoi(argv[i]),atoi(argv[i+1])};
 unsigned char *z=calloc(N+1,1);
 int *p=malloc((N/2+1)*sizeof(int)),n=0;
 for(int j=3;j*j<=N;j+=2)if(!z[j])for(int k=j*j;k<=N;k+=2*j)z[k]=1;
 for(int j=3;j<=N;j+=2)if(!z[j])p[n++]=j;
 free(z);n--;if(n<=0)return 2;
 int *g=malloc(n*sizeof(int)),*f=malloc(n*sizeof(int)),*raw=malloc(n*sizeof(int));
 for(int i=0;i<n;i++)raw[i]=f[i]=g[i]=(p[i+1]-p[i])/2-1;
 int r=0,L=n, hmax=0,hit=-1,score=0;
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
 int early=r,fastStart=r, startL=L,from=0;
 if(hit<0&&L>0&&hmax>0){
  int W=(L+63)/64+1,H=hmax+2,ns=0;
  size_t size=(size_t)W*H*sizeof(U);
  U *data=calloc((size_t)W*H,sizeof(U));
  U **A=malloc(H*sizeof(U*));
  for(int j=0;j<H;j++)A[j]=data+(size_t)j*W;
  for(int i=0;i<L;i++){
   if(g[i])put(A[0],i);
   int h=(f[i]-g[i])/2;
   for(int j=1;j<=h;j++)put(A[j],i);
  }
  Snap *SS=calloc(L/STEP+2,sizeof(Snap));
  for(;L>0;L--,r++){
   if(A[1][0]&1){
    hit=r;int h=1;while(A[h+1][0]&1)h++;score=b(A[0],0)+2*h;break;
   }
   if((r-early)%STEP==0){SS[ns].v=malloc(size);memcpy(SS[ns].v,data,size);SS[ns++].d=r;}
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
  if(hit>=0){
   int d=hit,j=0;
   for(int si=ns-1;si>=0&&d>early;si--){
    int b0=SS[si].d;if(b0>=d)continue;int k=d-b0;
    U* S=SS[si].v;
    unsigned char *aa=malloc(k+1),*hh=malloc(k+1),*pr=malloc((size_t)k*k);
    for(int t=0;t<=k;t++){
     aa[t]=b(S,j+t);unsigned char h=0;
     while(h<hmax&&b(S+(size_t)(h+1)*W,j+t))h++;hh[t]=h;
    }
    for(int a=0;a<k;a++)for(int t=0;t<k-a;t++){
     int x=aa[t], y=aa[t+1],h=hh[t]-(x<y),k0=hh[t+1]-(y<x);
     pr[a*k+t]=k0>h;hh[t]=h>k0?h:k0;aa[t]=x^y;
    }
    int move=0; for(int a=k-1;a>=0;a--)move+=pr[a*k+move];
    j+=move;d=b0;
    free(aa);free(hh);free(pr);
   }
   from=j;
  }
  for(int i=0;i<ns;i++)free(SS[i].v);
  free(SS);free(data);free(A);
 }
 if(hit<0){
  printf("CERT %d %d %d %d %d\n",N0,p[n],fastStart,hmax,r);
  return 0;
 }
 int k=early,j0=from;
 int *aa=malloc((k+1)*sizeof(int)),*ff=malloc((k+1)*sizeof(int)),*ml=calloc(k+1,sizeof(int));
 unsigned char *pr=malloc((size_t)(k+1)*(k+1));int*qual=malloc((size_t)(k+1)*(k+1)*sizeof(int));
 for(int i=0;i<=k;i++)aa[i]=ff[i]=raw[j0+i];
 for(int a=0;a<k;a++)for(int i=0;i<k-a;i++){
  int x=aa[i],y=aa[i+1], lx=dirty(a,j0+i,x),ly=dirty(a,j0+i+1,y);
  int v=ff[i]-ly,w=ff[i+1]-lx,cl=ml[i]+(y>ly),cr=ml[i+1]+(x>lx),take=w>v||(w==v&&cr<cl);
  pr[a*(k+1)+i]=take;qual[a*(k+1)+i]=take?(x>lx?x:0):(y>ly?y:0);
  ff[i]=take?w:v;ml[i]=take?cr:cl;aa[i]=abs(y-x);
 }
 printf("FAIL %d %d %d %d %d %d %d\n",p[hit+1],hit,score,from,fastStart,hmax,ml[0]);
 int i=0;
 for(int a=k-1;a>=0;a--){int t=a*(k+1)+i,right=pr[t];if(qual[t])printf("MISSING %d %d %d\n",a,j0+i+1-right,qual[t]);i+=right;}
 return 0;
}
