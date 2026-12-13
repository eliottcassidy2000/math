# Every cap-three apex uses just one Lucas band of intervals

[Euler's two-defect reconstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/3c339a07f5077d0805ba841336bb4e11ed93fc5a)
works for an arbitrary interval polynomial. The actual
[cap-three Gilbreath interval polynomial](https://github.com/eliottcassidy2000/math/commit/9a52b512f075feb833733ab4338f4708ae21315d)
is much more rigid: its entire interval matrix is decided by a
single integer read from the parity triangle. This covers
cyclic-chart and ordinary reversal comparisons without trying
to read them separately.

## The rigidity theorem

Use a top cone of n≥2 entries with cap 3 and parity word p.
Let a−1 be the largest depth at which the parity row is
not identically zero; if p is identically zero, set a=1.
Write z_i=1 when the top entry is 0 or 3. Define the high bit
as one if the integer apex is 2 or 3. Then

    H(z)= XOR over j ⊆_bits (n−a) of (product of z_i for j≤i<j+a).

The apex parity is zero unless a=n, in which case it is one.
Only one interval length a occurs, and the number of terms is
exactly 2^popcount(n−a). In particular for fixed n the sharp
maximum number of terms is the largest power of 2 not exceeding n.
The reverse-order chart has the same polynomial, not just the
same number of terms.

**Proof.** Immediately below the last nonzero parity row is
an all-zero row, so the last nonzero row itself is constant
one (or is a single bottom one). Its high bits are the
extreme-alphabet interval products. Below it, every high-bit
row follows plain XOR because the outputs all have even parity.
Lucas gives the displayed submask sum. In the all-zero parity
case the high bits initially are 1+z_i, and the constants
cancel in the final nontrivial Pascal sum. Every a in 1,…,n
can occur: solve the binary recurrence of order a−1 with
constant-one output on the last nonzero row and take further
differences. Maximizing popcount over 0,…,n−1 proves the sharp
term count. Finally j↦(n−a)−j is the submask complement and
reflects each interval about the midpoint. The depth a−1
can also be read as the last nonzero coefficient of the left
Pascal edge: the edge coefficients of any row and its descendants
form an invertible Pascal coordinate system.

## What one- and two-defect experiments can recover

For a<n take the all-on word and switch off one mark at a time.
The vector of changes over F₂ has generating polynomial

    V(X) = (1+X)^(n−a) · (1+X+⋯+X^(a−1))
         = (1+X)^(n−a−1) · (1+X^a).

All dyadic lengths a<n alias in this read, with V=(1+X)^(n−1).
Every non-dyadic length is uniquely determined: write a=2^v d
with d odd>1; the non-unit roots have maximal order d and common
multiplicity 2^v. The case a=n is separated by the all-on value.
Thus the two-defect recovery is not redundant. In the actual
Gilbreath family we do not need a full rectangle census: anchor
one defect at the very first slot. The mixed defect with any
other slot j is one exactly when j<a, since only one selected
interval contains slot zero. A binary search of these mixed tests
recovers the whole interval matrix. A rule accepting only when
reversing the same parity chart changes the high bit accepts
nothing; a fair-extraction analogy based on reversal needs
another physical mark or another involution.

## Finite prime application

[The first missed corner at depth 63,645](https://github.com/eliottcassidy2000/math/commit/94fdb09c94fdb822ae50484e40dddde28283ba80)
uses a=36 in a 42-site cone. The submasks of 6 are 0,2,4,6,
precisely its four registered intervals; all four contain a
known nonextreme mark. Applying the cap-three check only to
left-strip cells that still have an orange *upper cap* repairs
the rest of the 65,536-half-gap run as well. The replay below
makes 14 cap updates using this test. It certifies all left
depths 0 through 65,535, without claiming anything past that.
The interpretation is exact but conditional: at any new
unresolved depth the input cap-three windows must still be
supplied and their surviving products must be checked.

```c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define SPAN 64
#define STRIP 192
static uint8_t cap[SPAN][STRIP];
#ifndef N
#define N 65536
#endif
#define X 1200000
#define K 8
static uint8_t s[X+1],p[K+1][N];
static int P[N+2],u[K+1][N];
static inline int mx(int a,int b){return a>b?a:b;}
static inline int mn(int a,int b){return a<b?a:b;}
static inline int near(int l,int h,int m){return m<l?l-m:m>h?m-h:(m-l)&1;}
static inline int dest(int a,int b,int c,int d,int m){return mx(mx(abs(a-m),abs(b-m))-near(c,d,m),mx(abs(c-m),abs(d-m))-near(a,b,m));}
static void box(int k,int j,int *z,const uint8_t *lo,const int *hi,int *best,int stop){
 if(*best>=stop)return;
 if(j==k+1){
   int t[9];for(int i=0;i<=k;i++)t[i]=z[i];
   for(int h=k;h>0;h--)for(int i=0;i<h;i++)t[i]=abs(t[i]-t[i+1]);
   *best=mx(*best,t[0]);return;
 }
 for(int v=lo[j];v<=hi[j];v+=2){z[j]=v;box(k,j+1,z,lo,hi,best,stop);}
}
static int cold(const uint8_t *r,int n){
 uint64_t p[64],P=0,F=0,Z=0;
 for(int i=0;i<n;i++){if(r[i]>3)return 0;uint64_t b=(uint64_t)1<<i;
  if(r[i]&1)P|=b;if(r[i]>1)F|=b;else if(r[i]&1)Z|=b;
 }
 p[0]=P;for(int j=1;j<n;j++)p[j]=p[j-1]^(p[j-1]>>1);
 uint64_t w=1, terms[64]={0};int k=0;
 for(int t=n-1;t>=0;t--){
  uint64_t odd=w&p[t], o=odd;
  while(o){int i=__builtin_ctzll(o);o&=o-1;uint64_t I=~(uint64_t)0<<(63-t);I>>=(63-t-i);
   if(I&Z)continue;
   uint64_t f=I&F;
   if(!f)k^=1; else terms[__builtin_ctzll(f)]^=(uint64_t)1<<(63-__builtin_clzll(f));
  }
  w^=odd;
  if(t)w^=w<<1;
  else while(w){int i=__builtin_ctzll(w);w&=w-1;k^=1;
   if((F>>i)&1)terms[i]^=(uint64_t)1<<i; else if(!((Z>>i)&1))k^=1;
  }
 }
 if(k)return 0;
 for(int i=0;i<n;i++)if(terms[i])return 0;
 return 1;
}
int main(void){
 int n=0;for(int i=2;i<=X&&n<N+2;i++)if(!s[i]){P[n++]=i;if(i<=X/i)for(int j=i*i;j<=X;j+=i)s[j]=1;}
 if(n!=N+2)return 1;
 for(int i=0;i<N;i++){u[0][i]=(P[i+2]-P[i+1])/2;p[0][i]=u[0][i]&1;}
 int first=-1, count=0, patched=0;
 for(int i=0;i<STRIP;i++)cap[0][i]=u[0][i];
 for(int t=1;t<N;t++){
   int h=t%(K+1),l=(t+K)%(K+1),k=(t+K-1)%(K+1);
   for(int i=0;i<N-t;i++){
    int m=mx(u[l][i]-p[l][i+1],u[l][i+1]-p[l][i]);
    if(t>1){int a=p[k][i],b=u[k][i],c=p[k][i+2],d=u[k][i+2];m=mn(m,mx(dest(a,b,c,d,p[k][i+1]),dest(a,b,c,d,u[k][i+1])));}
    p[h][i]=p[l][i]^p[l][i+1];
    if(m>1&&i<128)for(int d=3;d<=K&&d<=t&&m>1;d++){
      int k0=(t-d)%(K+1),product=1;
      for(int j=0;j<=d&&product<=4096;j++)product*=1+(u[k0][i+j]-p[k0][i+j])/2;
      if(product<=4096){int z[9],f=0;box(d,0,z,p[k0]+i,u[k0]+i,&f,m);m=mn(m,f);}
    }
    if(m>1&&i<128&&t>=63645)for(int d=9;d<64;d++){
   if(cold(cap[(t-d)%SPAN]+i,d+1)){m=p[h][i];patched++;break;}
  }
  u[h][i]=m;
  if(i<STRIP)cap[t%SPAN][i]=m;
    if((m&1)!=p[h][i])return 2;
   }
   if(u[h][0]>1){if(first<0)first=t;count++; if(count<10)printf("fail %d %d\n",t,u[h][0]);}
 }
 printf("patched=%d\n",patched); printf("N=%d last_prime=%d first=%d count=%d\n",N,P[N+1],first,count);
}
```

Expected:
```
patched=14
N=65536 last_prime=821651 first=-1 count=0
```
