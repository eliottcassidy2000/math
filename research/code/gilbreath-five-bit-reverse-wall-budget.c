
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
typedef uint64_t U;
static int bit(U*a,int j){return (a[j>>6]>>(j&63))&1;}
static U get(U*a,int w){return w<0?0:a[w];}
static U pref(U x){x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x^(x<<32);}
static U mask(int len){return len%64?((UINT64_C(1)<<(len%64))-1):~UINT64_C(0);}
static int n,r0,Hcap,W,*pr,*raw,*bb;static U *g,*old,*A,*B;
static void early(int *arg,int fixes,int measure){
 int *f=malloc(4*n),*x=malloc(4*n);memcpy(f,raw,4*n);memcpy(x,raw,4*n);
 int hi=0,nsite=0,fail=0;
 for(int r=0;;r++){
  int L=n-r,h=0,max=0;
  for(int i=0;i<L;i++){assert((f[i]-x[i])%2==0);int u=(f[i]-x[i])/2;if(u>h)h=u;if(x[i]>max)max=x[i];nsite+=x[i]>=32;}
  if(h>hi)hi=h;
  if(f[0]>1&&!fail)fail=r+1;
  if(max<=1 || L==1){
   if(measure){r0=r;Hcap=h;fprintf(stderr,"binary=%d earlyMax=%d boundaryMax=%d tolls=%d n=%d\n",r,hi,h,nsite,n);}
   else {
    assert(r0==r);
    int bad=0,m=0;for(int i=0;i<L;i++){int u=(f[i]-x[i])/2;assert(u<=Hcap&&x[i]==bit(g,i));if(u&&bit(A+W*u,i)){bad++;if(!m)m=i+1;}}
    printf("surviving-starts=%d first-column=%d early-fail-age-plus-one=%d\n",bad,m-1,fail);fflush(stdout);
   }
   break;
  }
  for(int i=0;i<L-1;i++){
   int a=x[i],b=x[i+1],d0=a&31,d1=b&31;
   if(a>=32||b>=32)for(int k=0;k<fixes;k++)if(arg[2*k]==r){if(arg[2*k+1]==i)d0=a;if(arg[2*k+1]==i+1)d1=b;}
   int u=f[i]-d1,v=f[i+1]-d0;f[i]=u>v?u:v;x[i]=abs(a-b);
  }
 }
 free(x);free(f);
}
int main(int argc,char** argv){
 int top=atoi(argv[1]);
 char *z=calloc(top+1,1);pr=malloc((top/2+1)*4);
 for(int j=3;j*j<=top;j+=2)if(!z[j])for(int k=j*j;k<=top;k+=2*j)z[k]=1;
 for(int j=3;j<=top;j+=2)if(!z[j])pr[n++]=j;free(z);n--;
 raw=malloc(4*n);int P=1;while(P<n)P*=2;bb=calloc(P,4);
 for(int i=0;i<n;i++)bb[i]=(raw[i]=(pr[i+1]-pr[i])/2-1)&1;
 for(int s=1;s<P;s*=2)for(int i=0;i<P;i++)if(i&s)bb[i]^=bb[i^s];
 early(NULL,0,1);
 W=(n-r0+63)/64+1;g=calloc(W,8);old=calloc(W,8);A=calloc((Hcap+1)*W,8);B=calloc((Hcap+1)*W,8);
 for(int h=1;h<=Hcap;h++)A[W*h]=1;g[0]=bb[n-1];
 for(int r=n-2;r>=r0;r--){
  int L=n-r,C=(L+63)/64,carry=bb[r];
  for(int w=0;w<C;w++){U p=pref((g[w]<<1)|(get(g,w-1)>>63));old[w]=p^(-(U)carry);carry=old[w]>>63;}
  old[C-1]&=mask(L);
  for(int w=0;w<C;w++){
   U l=~old[w]&((g[w]<<1)|(get(g,w-1)>>63)),q=~old[w]&g[w];
   U p0=0,p1=0;
   for(int h=1;h<=Hcap;h++){
    U *T=A+W*h,*R=B+W*h;
    U t0=(T[w]<<1)|(get(T,w-1)>>63),t1=T[w];
    R[w]=(t0&~l)|(p0&l)|(t1&~q)|(p1&q);
    if(w==0)R[w]|=1;
    if(w==C-1)R[w]&=mask(L);
    p0=t0;p1=t1;
   }
  }
  U *sw=g;g=old;old=sw;sw=A;A=B;B=sw;
 }
 for(int h=1;h<=Hcap;h++){int k=0;for(int w=0;w<W;w++)k+=__builtin_popcountll(A[W*h+w]);fprintf(stderr,"h=%d can-break=%d\n",h,k);}
 if(argc>2){int *args=calloc(2*argc,4),k=0;for(int j=2;j<=argc;j++){if(j==argc||!strcmp(argv[j],"-")){if(j<argc||k){assert(k%2==0);early(args,k/2,0);}k=0;}else args[k++]=atoi(argv[j]);}}
}
