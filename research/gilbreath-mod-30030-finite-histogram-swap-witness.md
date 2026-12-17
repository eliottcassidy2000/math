# A certified finite Gilbreath swap delay through the prime thirteen

The [unbounded wheel through seven](https://github.com/eliottcassidy2000/math/blob/4e1d012d5e56b3802063722d100256f1a516f531/research/gilbreath-mod-210-wheel-unbounded-histogram-swap.md) and [Euler's wheel through eleven](https://github.com/eliottcassidy2000/abstract-structures/blob/400fd65dbde10d9014c024d571fe48e36ae2234f/research/gilbreath-mod-2310-unbounded-histogram-swap.md) use exact periodic tail certificates. Here the wheel through thirteen has a concrete finite witness with a much broader true prime prefix. **No unbounded family is claimed at this wheel.**

Start with actual consecutive primes through 724721. Append 8192 gaps equal to 30030, then 45050, 213762936, and 60060. Swap the first 30030 with the terminal 60060. The leading walls both stay 1 through the append of 45050. At the next append the control remains 1 and the edit has wall **58,873,547**. The control also has wall 1 on the final donor. This is an exact integer check; all new entries are synthetic wheel survivors.

The three post-prefix label residues used are 4001, 19021 and 28417 modulo 30030; all are units and the donor leaves the final residue unchanged. The edit simply adds 30030 to each shifted intermediate label before the donor, leaving the complete residue word, endpoint and raw gap histogram unchanged.

The one-dimensional theorem for [literal dyadic fold periods](https://github.com/eliottcassidy2000/math/blob/e9a3d1983a12929c8782bf46614345267a4abff3/research/gilbreath-fold-tails-eventually-dyadic-over-the-reals.md) guarantees eventual periodicity of the corresponding fixed tails, but neither locates the period here nor says the wall remains 1 through the eventual cycle. In a separate exploratory run both walls remained 1 through 1,500,002 repeated gaps with the first edit; that run gives a finite agreement horizon, not an exposing swap at its endpoint. The replay below is for the complete disrupting witness, including restoration of the endpoint by the donor.

## A second witness with 2^20 repeated gaps

Keep the same prime prefix, first/terminal swap, and first exit gap 45050. Using **1,048,576** repetitions and replacing the second exit gap by **15,785,643,978** gives wall 1 versus **22,217,729**, with the unedited donor staying 1. The ending residue is 3109 mod 30030, which is a unit. This was independently checked by evolving both fixed tails through all the repeated positions and then applying the full 64-bit exit fold. It is still a finite result; increasing the delay does not verify a closing periodic state.

## Standalone replay (C++17)

With no argument it checks the smaller fixture. Pass any argument for the larger one (which uses about 122 billion elementary fold operations in the two tail replays).

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=long long; using V=vector<I>;
V fold(const V &a,I x){V b; b.reserve(a.size()+1);b.push_back(x);for(I z:a)b.push_back(x=abs(x-z));return b;}
void step(V& a){I x=0;for(I &z:a){x=abs(x-z);z=x;}}
I wall(const V& a,I x){for(I z:a)x=abs(x-z);return x;}
int main(int argc,char**){
 constexpr int p=724721;
 constexpr I G=30030,h=45050;
 const bool large=argc>1;
 const int n=large?1048576:8192;
 const I y=large?15785643978LL:213762936LL;
 const I edited=large?22217729:58873547;
 vector<bool>S(p+1);V e;e.reserve(p/8);int prev=2;
 for(int l=2;l<=p;l++)if(!S[l]){
  if(1LL*l*l<=p)for(int v=l*l;v<=p;v+=l)S[v]=true;
  if(l==2)continue;
  I d=l-prev;prev=l;for(I &z:e){I q=abs(d-z);z=d;d=q;} e.push_back(d);assert(d==1);
 }
 assert(prev==p);
 V a=fold(e,G), b=fold(e,2*G);
 assert(a.back()==1&&b.back()==1);
 a=fold(a,G);b=fold(b,G);
 assert(a[0]==G&&a[1]==0&&b[0]==G);
 a.erase(a.begin(),a.begin()+2);b.erase(b.begin());
 for(int j=2;j<=n;j++){
  assert(a.back()==1&&b.back()==1);
  if(j<n){step(a);step(b);}
 }
 V A(n,0),B(n-1,0);A[0]=B[0]=G;
 A.insert(A.end(),a.begin(),a.end());B.insert(B.end(),b.begin(),b.end());
 A=fold(A,h); B=fold(B,h);assert(A.back()==1&&B.back()==1);
 A=fold(A,y); B=fold(B,y);assert(A.back()==1&&B.back()==edited);
 assert(wall(A,2*G)==1);
 assert(gcd(p,G)==1&&gcd(p+h,G)==1&&gcd(p+h+y,G)==1);
 cout<<p<<" "<<n<<" "<<(p%G)<<" "<<((p+h)%G)<<" "<<((p+h+y)%G)<<" "<<B.back()<<"\n";
}
```

Expected output: `724721 8192 4001 19021 28417 58873547` or, with an argument, `724721 1048576 4001 19021 3109 22217729`.

The [wheel-phase distinction](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/05-knowledge/results/collatz_27_erasure_prime_clock_selector_20261208/README.md) separates agreement of addresses from agreement of the underlying trajectory; here the wall reads only one of those. The [admissible primorial predecessor construction](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/research/heraclitus_gilbreath_sparse_dyadic_predecessor_delay_admissible_exact_primorial_20261214.md) preserves a different predecessor read, without this genuine prime prefix and same histogram. The [literal two-band period result](https://github.com/eliottcassidy2000/math/blob/c218a5cefff83f0e483738b5d7c20084226123df/research/gilbreath-two-band-hot-runs-force-dyadic-period-and-sharp-density.md) obtains a different rigidity result for a two-band bit envelope; it does not shorten the literal state checked here.
