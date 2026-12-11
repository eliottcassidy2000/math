# The first 23 Rule 30 ears cover seven eighths of the odd dyadic classes

This extends the [first-15 clone calculation](euclid_rule30_clone_ear_dyadic_cylinders_20261211.md) using the archived emphasis on [fixed endpoint states](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48). The probe is unchanged: on the actual one-vertex-per-row tournament, replace the newest vertex by m transitive clones with its original external incidence. Here n counts old vertices; the next vertex is n. The source 0 must start every cloned path and can be deleted from every computation. This is not a claim about heights of unmodified Rule 30 rows or the positive-integer Collatz conjecture.

**Exact union.** For every b≥9, allowing any of the first 23 Rule 30 ears and any m≥b gives all odd classes modulo 2^b **except the two classes 7 and 9 modulo 32 and their lifts**. So the precise coverage fraction is 7/8. Both omitted classes refer to this finite choice of ears, not to all possible Rule 30 rows.

## How the lifting changes at row 23

As before, write the count as sum_j A_j j^m via the Stirling expansion of occupied gaps. With m≥b we need only odd j. On a class m=r+2^d u, with d≥1, put
```
L = sum_(j odd) A_j j^r (j^(2^d)−1);
W = min_(j>1 odd) v₂(A_j j^r (j^(2^d)−1)).
```
The divided difference of the power sum in u is L modulo 2^(W+d+1). For each j, the base j^(2^d) is 1 modulo 2^(d+2). After division by the exponent difference, the kth term of the binomial expansion for k≥2 loses at most v₂(k) powers of two, by binomial(h,k)/h=binomial(h−1,k−1)/k. It still gains at least d+1 powers relative to the linear term. The initial base raised to the smaller exponent contributes an error divisible by 2^(d+2). Hence when e=v₂(L)≤W+d, the divided difference has exact valuation e everywhere and the image is a full cylinder determined by the value at r modulo 2^e.

| Ear n | m class | Exact output cylinder(s) |
|---:|---|---|
| 16 | even / odd | 29 / 21 mod 32 |
| 17 | even / odd | 15 / 11 mod 16 |
| 18 | even / odd | 3 / 15 mod 16 |
| 19 | even / odd | 1 / 5 mod 16 |
| 20 | even / odd | 25 / 17 mod 32 |
| 21 | even / odd | 31 / 23 mod 32 |
| 22 | even / odd | 13 / 5 mod 32 |
| 23 | 0 mod 4 / 2 mod 4 | 335 / 79 mod 512 |
| 23 | odd | 127 mod 128 |

In the even lane of ear 23, the first-pass test fails: e=8 and W=6 at d=1. At d=2 both lanes have e=9 and W=7, and are certified separately. They reunite to the single cylinder 79 mod 256, which is already covered by ear 17. Neither it nor the odd lane repairs the two missing prefixes. The isolated values −7 and −3 from earlier ears are now already in the cylinder union via ears 20 and 16 respectively.

## Two-stage replay

Compile the occupied-gap recurrence as C++17 and run with argument 23. Its counts are computed modulo 2^32, enough for every valuation decision here. It reproduces the older coefficient DP on ears 8 through 15 despite dropping the forced source. Output columns C are the coefficients of k! S(m,k); A are the coefficients of j^m.
```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint32_t;
int main(int argc,char **argv){
 int last=argc>1?atoi(argv[1]):20;
 U X=1; vector<U>A(1,0);
 for(int n=1;n<=last;n++){
  if(n>=8){
   int N=n-1,all=(1<<N)-1;
   U I=(X>>1)&all,O=all^I;
   int L=2+min(__builtin_popcount(I),__builtin_popcount(O));
   vector<U>a(N);for(int i=0;i<N;i++)a[i]=(A[i+1]>>1)&all;
   size_t stride=N*L;
   vector<U>Z(size_t(all+1)*stride,0),c(L),coeff(L);
   for(int i=0;i<N;i++){auto p=Z.data()+size_t(1<<i)*stride+i*L;p[0]=1;if(O>>i&1)p[1]=1;}
   for(U s=1;s<U(all);s++)for(U u=s;u;u&=u-1){int i=__builtin_ctz(u);const U *p=Z.data()+size_t(s)*stride+i*L;
    U good=a[i], gap=((I>>i)&1)?O:0;
    for(U v=(all^s)&(good|gap);v;v&=v-1){int j=__builtin_ctz(v);U*t=Z.data()+size_t(s|(1<<j))*stride+j*L;
     if((good>>j)&1)for(int k=0;k<L;k++)t[k]+=p[k];
     if((gap>>j)&1)for(int k=1;k<L;k++)t[k]+=p[k-1];
    }
   }
   for(int i=0;i<N;i++){auto p=Z.data()+size_t(all)*stride+i*L;for(int k=1;k<L;k++){c[k]+=p[k];if((I>>i)&1)c[k]+=p[k-1];}}
   for(int k=1;k<L;k++){U cn=1;for(int j=1;j<=k;j++){cn=cn*(k-j+1)/j;coeff[j]+=c[k]*cn*((k-j)%2?-1:1);}}
   cout<<n<<" C";for(int k=1;k<L;k++)cout<<' '<<c[k];cout<<" A";for(int k=1;k<L;k++)cout<<' '<<coeff[k];cout<<endl;
  }
  for(int i=0;i<n;i++)A[i]|=((X>>i)&1)<<n;
  A.push_back(~X&((1u<<n)-1));X^=(X<<1)|(X<<2);
 }
}

```

Pipe the output into this Node.js checker, prepending `const raw=require("fs").readFileSync(0,"utf8");`. It checks the divided-difference thresholds and unions the exact cylinders. The 32 missing residues modulo 512 reduce to precisely 7 and 9 modulo 32.
```js
const val=x=>x===0?32:31-Math.clz32(x&-x);
const pow=(a,e)=>{let z=1;for(;e;e>>=1,a=Math.imul(a,a))if(e&1)z=Math.imul(z,a);return z;};
const rows=[];
const f=(n,A,d,r)=>{
 let W=32,S=0,U=0;const Q=2**d;
 for(let j=1;j<A.length;j+=2){
   const v=Math.imul(A[j],pow(j,r));U+=v;
   const w=Math.imul(v,pow(j,Q)-1);S=(S+w)|0;
   if(j>1)W=Math.min(W,val(w));
 }
 const e=val(S);
 if(e<32&&e<=W+d){rows.push([n,d,r,e,(U>>>0)&(2**e-1),W]);return;}
 if(d===12){rows.push([n,d,r,-1,0,W]);return;}
 f(n,A,d+1,r);f(n,A,d+1,r+Q);
};
for(const s of raw.trim().split("\n")){
 const [p,b]=s.split(" A "),n=+p.split(" ")[0],A=[0,...b.split(" ").map(Number)];
 f(n,A,1,0);f(n,A,1,1);
}
const emax=Math.max(7,...rows.map(x=>x[3]));
const missing=Array.from({length:2**(emax-1)},(_,i)=>2*i+1).filter(i=>!rows.some(x=>x[3]>=0&&i%(2**x[3])===x[4]));
console.log({extra:rows.filter(x=>x[0]>=16),emax,missingCount:missing.length,missing:missing.slice(0,24)});
```


## Row 24 check: both parity images coincide

A tighter array stores only states whose endpoint belongs to their subset, deleting the endpoint's known 1 bit from the physical index. Sixteen-bit count slots suffice for this replay and cost 1.98 GiB at n=24. All calculations in the following output are read modulo 2^16; high digits outside that precision are immaterial. Its divided-difference certificate gives e=W=6 in **both** exponent parities, both at residue 27 modulo 64. It does not repair either missing class. The exact union above thus holds through 24 genuine ears.

```text
24 C 1267705 1218935 1042440 1004082 1027960 1161480 1191616 1223248 1210112 508032 A 477763 4294750419 4292933648 11419890 4269998472 32108424 4268973120 13193680 4291097088 508032
```
```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint32_t;
int main(int argc,char **argv){
 int last=argc>1?atoi(argv[1]):20;
 U X=1; vector<U>A(1,0);
 for(int n=1;n<=last;n++){
  if(n>=24){
   int N=n-1,all=(1<<N)-1;
   U I=(X>>1)&all,O=all^I;
   int L=2+min(__builtin_popcount(I),__builtin_popcount(O));
   vector<U>a(N);for(int i=0;i<N;i++)a[i]=(A[i+1]>>1)&all;
   size_t stride=N*L;
   vector<uint16_t>Z(size_t(all+1)*stride/2,0); vector<U>c(L),coeff(L);
   auto cell=[&](U s,int i){const U t=(s&((1u<<i)-1))|((s>>(i+1))<<i);return Z.data()+size_t(t)*stride+i*L;};
   for(int i=0;i<N;i++){auto p=cell(1u<<i,i);p[0]=1;if(O>>i&1)p[1]=1;}
   for(U s=1;s<U(all);s++)for(U u=s;u;u&=u-1){int i=__builtin_ctz(u);const auto *p=cell(s,i);
    U good=a[i], gap=((I>>i)&1)?O:0;
    for(U v=(all^s)&(good|gap);v;v&=v-1){int j=__builtin_ctz(v);auto*t=cell(s|(1u<<j),j);
     if((good>>j)&1)for(int k=0;k<L;k++)t[k]+=p[k];
     if((gap>>j)&1)for(int k=1;k<L;k++)t[k]+=p[k-1];
    }
   }
   for(int i=0;i<N;i++){auto p=cell(all,i);for(int k=1;k<L;k++){c[k]+=p[k];if((I>>i)&1)c[k]+=p[k-1];}}
   for(int k=1;k<L;k++){U cn=1;for(int j=1;j<=k;j++){cn=cn*(k-j+1)/j;coeff[j]+=c[k]*cn*((k-j)%2?-1:1);}}
   cout<<n<<" C";for(int k=1;k<L;k++)cout<<' '<<c[k];cout<<" A";for(int k=1;k<L;k++)cout<<' '<<coeff[k];cout<<endl;
  }
  for(int i=0;i<n;i++)A[i]|=((X>>i)&1)<<n;
  A.push_back(~X&((1u<<n)-1));X^=(X<<1)|(X<<2);
 }
}

```
