# The 31# Gilbreath wheel has exact eventual period 65536·(2^1620−1)

**Finite sieve model, original spatial addresses.** The 31# wheel becomes binary apart from its leading 1 at [fold 75](https://github.com/eliottcassidy2000/math/blob/504a727f6b02305ff7d909cf480c35c03a88f633/research/littlewood-gilbreath-31-primorial-wheel-streaming-wall.md). Its tail and full row first recur at fold 65,536, and the exact period thereafter is **65536·(2^1620−1)**. The period is not a statement about the actual prime tape.

Let L=30,656,102,400 be the gap count. Set B=65,536 and m=L/B=467,775. Here m=3^5·5^2·7·11 and 2 has multiplicative order 1620 modulo m (check the powers at 1620 and its quotients by 2,3,5). The normalized parity tail evolves by T=I+S, with (Sv)_i=v_{i+1}. This parity identity holds even before the binary wall. The small prime prefix and seam have fewer than B non-leading coordinates. The [preperiod and prefix argument](https://github.com/eliottcassidy2000/math/blob/b89d6ce77b7785761c3f93e0dc2789fb43767f86/research/hardy-gilbreath-primorial-wheels-exact-time-preperiod.md) applies: the X+1-primary part of X^L−1 has height exactly B (the sum of normalized gaps is odd); on the other primary factors the operator is invertible. All its nonzero eigenvalues are in F_(2^1620), and nilpotent exponents on the tail and the added prefix are at most B. Thus the eventual period divides the asserted number for the full row as well as the tail.

To certify equality I extend [the 23#/29# ranked-strand method](https://github.com/eliottcassidy2000/math/blob/56ef51c45ea3f6bf2b02bf4defbc40f12b464166/research/gilbreath-23-29-exact-maximal-time-period-one-ranked-strand.md). Put H=B/2. Since T^H=I+S^H, keeping the parity gaps at indices 0,H,2H,… gives a cycle of length 2m=935,550. Two sampled folds give exactly the original parity row at the first recurrent time B restricted to this strand. The replay checks that the strand is fixed by 2(2^1620−1) sampled folds and *not* fixed by that number divided by any prime factor. Its exact sampled period forces the full period B(2^1620−1): any full period P yields sampled period dividing P/gcd(P,H), and P already divides B(2^1620−1). All 65 proper prime quotients are rejected, including the missing binary bit. Each rejection changes at least 465,344 strand bits, with one changed bit in the first seven indices. The checks use the actual forward shift, rotating the bit-packed vector right.

### Rank-select and arithmetic replay

Generate the 29# gap wheel, building stages from the circumference-two seed. Lifting by a prime q repeats the wheel q times and retains exactly the endpoints not divisible by q, summing intervening gaps. For 31, compute the count of endpoints in each residue bucket per 128-gap block of the 29# wheel. For each of the 31 copies, its circumference phase selects the discarded bucket. A block without the next sampled gap rank is skipped using its exact retained count; otherwise its endpoints are read in order. At a sampled endpoint, walk backward over the preceding discarded endpoints, so the selected parity is that of the *merged* gap. The code checks the cardinalities and hashes the entire length-935,550 byte strand.

The 64 distinct odd factors of 2^1620−1 come from the published [Cunningham tables](https://homes.cerias.purdue.edu/~ssw/cun/pmain1126a.txt) and [appendix](https://homes.cerias.purdue.edu/~ssw/cun/appa1126a.txt). The checker does not assume completeness or primality on that basis. It verifies complete division, deterministic Miller–Rabin with the seven standard 64-bit bases for the small factors, and full n−1 Pocklington certificates for the three large factors and their large prime dependencies. Jumping folds uses one cyclic shift and XOR per set exponent bit. The printed forward witness table has SHA-256 8c4e85fb83c27fdb87aa40ebd18a3735b53a32bd2cd3ac57d3a58c31033969f6.

~~~cpp
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>
using namespace std;
int main(){
 vector<unsigned char> g{2};
 for(int p:{3,5,7,11,13,17,19,23,29}){
  vector<unsigned char> a; a.reserve(g.size()*(p-1)); int r=1,d=0;
  for(int q=0;q<p;q++)for(int x:g){r+=x; if(r>=p)r%=p;d+=x;
   if(r){if(d>255)throw runtime_error("gap overflow");a.push_back(d);d=0;}}
  if(d||a.size()!=g.size()*(p-1))throw runtime_error("wheel");
  g.swap(a);
 }
 const uint64_t L=g.size(),H=32768,N=L*30;
 const size_t K=128,B=(L+K-1)/K;
 vector<uint8_t> sr(B), tab(B*31);
 int base=1;
 for(size_t b=0;b<B;b++){
  sr[b]=base;
  for(size_t i=b*K;i<min((b+1)*K,L);i++){
   base=(base+g[i])%31;tab[31*b+base]++;
  }
 }
 const int width=(base+30)%31;
 uint64_t pos=0,target=0;
 vector<unsigned char> bits;
 for(int c=0;c<31;c++){
  int off=c*width%31,bad=(31-off)%31;
  for(size_t b=0;b<B;b++){
   size_t lo=b*K,hi=min((b+1)*K,L),n=hi-lo-tab[31*b+bad];
   if(target>=pos+n){pos+=n;continue;}
   int z=(sr[b]+off)%31;
   for(size_t i=lo;i<hi;i++){
    z=(z+g[i])%31;if(z==0)continue;
    if(pos==target){
     int gap=g[i],pred=(z-g[i]%31+31)%31;
     size_t j=(i+L-1)%L;
     while(pred==0){gap+=g[j];pred=(pred-g[j]%31+31)%31;j=(j+L-1)%L;}
     if(gap%2)throw runtime_error("gap parity");
     bits.push_back((gap/2)&1);target+=H;
    }
    pos++;
   }
  }
 }
 if(pos!=N||target!=N||bits.size()!=N/H)throw runtime_error("strand");
 ofstream out("wheel31.raw",ios::binary);out.write(reinterpret_cast<const char*>(bits.data()),bits.size());
 fprintf(stderr,"%lu %lu %lu %d\n",L,N,bits.size(),width);
}
~~~

Compile and run: `g++ -O3 -std=c++17 ranked.cpp -o ranked && ./ranked`. Save the following two small data blocks as factors.txt and pock.txt, respectively.

~~~text
3 5 7 11 13 19 31 37 41 61 73 109 151 163 181 271 331 541 631 811 1321 1621 2593 6481 9721 15121 23311 30241 49681 54001 71119 87211 135433 246241 262657 279073 348031 537841 3618757 6876901 18837001 29247661 74967931 97685839 106979941 168410989 272010961 1511474581 2437880491 2458695061 3934029061 4977454861 448217524891 9893662806061 10360573664851 49971617830801 165041853060421 385838642647891 1969543281137041 11096527935003481 166242935471754241 1583423452213582178911805893942695192421 4343952637722706853771280086533392805261 17645665556213400107370602081155737281406841
~~~

~~~text
{1583423452213582178911805893942695192421: [6, [(2, 2), (3, 6), (5, 1), (11, 1), (9872948324065233688189337161383559, 1)]], 9872948324065233688189337161383559: [6, [(2, 1), (3, 1), (227, 1), (1301, 1), (2955153294559, 1), (1885438823553601, 1)]], 4343952637722706853771280086533392805261: [7, [(2, 2), (3, 4), (5, 1), (13170151, 1), (203600721472961375833568795473, 1)]], 203600721472961375833568795473: [10, [(2, 4), (3, 1), (1657, 1), (2559856184280846105330527, 1)]], 2559856184280846105330527: [5, [(2, 1), (1279928092140423052665263, 1)]], 1279928092140423052665263: [5, [(2, 1), (17, 1), (83, 1), (1733911, 1), (261578328300011, 1)]], 17645665556213400107370602081155737281406841: [34, [(2, 3), (3, 4), (5, 1), (7, 3), (3769, 1), (27847, 1), (37392599, 1), (111224327, 1), (36375495875083, 1)]]}
~~~

~~~python
from math import gcd, prod
from pathlib import Path
import ast, hashlib
C=ast.literal_eval(Path("pock.txt").read_text())
def prime(n):
    if n < 2: return False
    if n >= 1<<64:
        a, factors=C[n]
        N=prod(p**e for p,e in factors)
        return (N==n-1 and pow(a,N,n)==1 and
                all(prime(p) and gcd(pow(a,N//p,n)-1,n)==1 for p,e in factors))
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0:return n==p
    d=n-1; j=0
    while d%2==0:d//=2;j+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if not a%n:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(j-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
r=Path("wheel31.raw").read_bytes()
assert hashlib.sha256(r).hexdigest()=="62f533b8e6fda43d750594705dd96f4751c50bde21839367e6f26e238a2f3339"
m=len(r);assert m==935550 and max(r)==1
w=int.from_bytes(bytes(sum(a<<j for j,a in enumerate(r[i:i+8])) for i in range(0,m,8)),'little')
M=(1<<m)-1
def T(e,v):
    i=1
    while e:
        if e&1:v^=v>>i | (v<<(m-i))&M
        i=(2*i)%m;e>>=1
    return v
w=T(2,w)
Q=(1<<1620)-1
F=list(map(int,Path("factors.txt").read_text().split()))
assert len(F)==len(set(F))
for p in F:
    assert Q%p==0 and prime(p)
    while Q%p==0:Q//=p
assert Q==1
Q=2*((1<<1620)-1)
assert T(Q,w)==w
out=[]
for p in [2]+F:
    z=T(Q//p,w)^w
    assert z
    out.append((p,z.bit_count(),(z&-z).bit_length()-1))
print(len(out),min(x[1] for x in out),max(x[1] for x in out),max(x[2] for x in out))
for x in out: print(*x)
~~~
