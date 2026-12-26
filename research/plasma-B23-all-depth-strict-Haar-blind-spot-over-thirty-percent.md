# More than 30.74% Haar blind spot for every strict smaller-rival depth on the B23 Collatz word

26 December 2026. Extend the [primitive head normalization](https://github.com/eliottcassidy2000/math/commit/deaa43d18c56f1ed81dea168f2df9724d97fca6d), the [paired-word carry compiler](https://github.com/eliottcassidy2000/each-problem/commit/e5b9a5b5e39ef85cabe17f096a3baa8be4e353d0), and the [all-depth first-passage Haar bound](https://github.com/eliottcassidy2000/each-problem/commit/79a0e23393cf57e40ecb9ee2a31f8ea9b69f5e9d). We directly enumerate the finite union through extra depth **21**, then sum the actual first-crossing composition masses to 200, an exact tilted remainder, and the entire large-debt series. The resulting lower bound on the infinite complement is **0.3074869910855… > 0.3074**, conditional on the fixed forward word. This is a positive-measure obstruction in the ternary parameter space to strict affine endpoint-only descent; it does not show that its complement contains an ordinary positive integer, let alone a Collatz counterexample.

## 1. Literal prefix, ordinary ancestors and equal slopes

Use shortcut Collatz on the fixed parity word
```
w=11110110110010110101101, B=23, a=15, C=42682267,
n=1037423 mod 2^23.
```
The receipt is y=(3^15 n+C)/2^23. Each nonempty forward prefix has 3^(odd count)>2^(prefix length), checked by integer powers. Therefore every positive legal n stays above its starting value toward this receipt.

A smaller strict-slope rival with r<=15 odd operations would have exponent cost E satisfying 2^E 3^(15-r)<2^23. This conditional y-residue modulo 3^r is independent of n. The inverse recursion tested every legal exponent sequence within the exact budget, with an odd inverse costing e>=1 and map x->(2^e x-1)/3. No compatible strict competitor exists: for r=0..15 the cost caps (minus one denotes no eligible cost) are
```
-1,0,2,3,5,7,8,10,11,13,15,16,18,19,21,22.
```
At r=15 the exact low-trit search visited 74 nodes and found no full branch; all smaller r separately failed. Initial forward even-only prefixes of a rival can only increase its inverse cost and can be removed. Equal leading slopes require identical total shortcut and odd counts by unique prime factorization; the a-odd suffix compiler at debt zero has exactly one carry, delta=0. Thus no distinct equal-slope affine intercept lands at this endpoint.

Any smaller strict rival joining an earlier prefix endpoint can follow the remainder of the original word, preserving the strict ratio relative to n. Therefore the terminal-receipt blind spot also covers the whole marked prefix. Nothing here excludes later forward endpoints or finite-size affine effects in words with larger leading multiplier.

## 2. Direct finite union, retaining all overlap

An a-odd alternative suffix of B+d shortcuts has integral initial X=2^d n+delta, where delta=(2^d C-C')/3^a and C' is the alternative affine constant. Enumerate its last-to-first odd positions with the exact ternary carry; its possible delta values are independent of n, and no rival suffix needs to have been retained in an ancestor table. Exact affine equality to the integer receipt ensures the suffix parity cylinder. Let N_d count distinct delta. For d=0..22:
```
1,3,5,8,12,21,35,56,101,179,312,520,858,1399,2255,3618,5719,8909,13706,20780,31161,46198,67781
```
A primitive longer head with h odd inverses and cumulative costs E_j has d+E_j>floor(j alpha) before h and d+E_h<=floor(h alpha), alpha=log2 3. Its residue lane is
```
n=2^(-d)(A_h*2^(-E_h)-delta) mod 3^h,
A_j=2^(e_j) A_(j-1)+3^(j-1).
```
Use only first crossings, which have precisely the upper cost E_h=floor(h alpha)-d (including h=1). Mark all selected residues on a physical bitset at each depth, propagating lower-depth hits to their three children. This counts the actual union, not a sum of head or suffix masses. At h=21 the exact cumulative union is
```
6,622,635,078 / 10,460,353,203 = 0.633117730298…
```
The final depth has 25,900,290 primitive exponent words and 107,077,819 marked (head,suffix carry) pairs; an independent prefix-sum count DP reproduced both totals. Only 10,213,353 ternary addresses at that depth newly enter the union. Earlier h=12 reproduces 331,985/531,441. The intermediate ledger:
```
h   # cumulative covered     # new at h
12        331985                3245
14        3001891              14026
16       27088569              71550
18      244183819             386698
19      734713525            2162068
21     6622635078           10213353
```
At omitted depths the prior covered count simply triples. The independent h19 run yielded the same result as the h21 native run at every common layer.

## 3. Rigorous tail, with no independence assumptions

For debts d<=22 and 22<=h<=200 count the first-crossing words C_(h,d) using the exact cumulative sum DP on E_j. Price each head at its lane mass 3^-h and each carry by N_d. This middle tail is a union bound, retaining no assumption of independence or disjointness; the exact rational sum is below 0.059333885.

For h>200 use the tilted geometric distribution p(e)=3*4^-e, e>=1. Its total is one. At a first crossing, 2^(d+E_h)<3^h, so 3^-h<=4^-d (3^h/4^E_h), the latter being 4^-d times the tilted word probability. The residual sum over all primitive head words of greater depth for fixed debt d is therefore <=4^-d P(tau_d>200). The same DP computes P(tau_d<=200) exactly by weighting each first crossing at its h and cost E_h by 3^h/4^E_h; the remainder is its complement. Multiplying by the exact N_d and summing 0<=d<=22 gives less than 0.000000360.

For d>=23, the range of C' over all a-odd-position words of length B+d fits between 0 and 2^(B+d-a)(3^a-2^a), by placing all a ones as late as possible. Therefore N_d<=2^(8+d)+1. All primitive lane mass at any h for a fixed carry is at most 4^-d by the tilted stopping argument. Sum the entire geometric debt tail:
```
sum_(d>=23) (2^(8+d)+1)4^-d = 2^-14 + (4/3)4^-23
< 0.000061036.
```
This includes every debt, even those much larger than the finite enumeration. Combining with the actual finite union gives lower bound
```
1 - 6622635078/3^21 - middle_exact - tilted_exact - debt_exact
=0.3074869910855267… > 3074/10000.
```
Every subtraction is rational; the short decimal bounds only display the result. The exact inequality is reproduced below by integer cross multiplication, not by trusting the rounded percentages.

## 4. Standalone finite union replay (C++)

Compile as `g++ -O3 -march=native suffix_union.cpp -o suffix_union`, run `./suffix_union 21`. The last bitset requires about 1.3 GB and the previous one about 0.44 GB. Use wider product arithmetic (128-bit integer) because at 3^21 the product of two residues can exceed unsigned 64-bit range.

```cpp

#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using I=int64_t;
string w="11110110110010110101101";
vector<int> pos;vector<U> p3;vector<int> fl;
vector<vector<I>> carries;
int a,B;
I imod(I x,I m){x%=m;return x<0?x+m:x;}
vector<I> compile(int d){set<I> bank;int L=B+d;function<void(int,int,I)> rec=[&](int i,int maxpos,I c){
 if(i==a){bank.insert(-c);return;}I target=1LL<<(d+pos[a-1-i]);I t=imod(target-c,3);if(!t)return;
 for(int j=maxpos;j>=a-1-i;j--)if((j%2?2:1)==t)rec(i+1,j-1,(c+(1LL<<j)-target)/3);
};rec(0,L-1,0);return {bank.begin(),bank.end()};}
bool get(const vector<U>&b,U i){return (b[i>>6]>>(i&63))&1;}
bool put(vector<U>&b,U i){U &v=b[i>>6],m=1ULL<<(i&63);if(v&m)return false;v|=m;return true;}
int main(int argc,char**argv){int H=argc>1?atoi(argv[1]):19;
 B=w.size();for(int j=0;j<B;j++)if(w[j]=='1')pos.push_back(j);a=pos.size();p3={1};fl={0};for(int h=1;h<=H;h++){p3.push_back(p3.back()*3);fl.push_back(63-__builtin_clzll(p3.back()));}assert(p3.back()<1ULL<<36);
 for(int d=0;d<=fl[H]-H;d++)carries.push_back(compile(d));
 vector<U> old(1);U oldcount=0;
 for(int h=1;h<=H;h++){
  U m=p3[h],prev=p3[h-1];vector<U> cover((m+63)/64);for(U i=0;i<prev;i++)if(get(old,i)){put(cover,i);put(cover,i+prev);put(cover,i+2*prev);}U total=3*oldcount,base=total,words=0,marks=0;
  for(int d=0;d<=fl[h]-h;d++){
   int E=fl[h]-d;
   U inv=(m+1)/2,invE=1,invd=1;for(int i=0;i<E;i++)invE=(U)((__uint128_t)invE*inv%m);for(int i=0;i<d;i++)invd=(U)((__uint128_t)invd*inv%m);
   vector<U> zdelta;for(I delta:carries[d])zdelta.push_back((m-(U)((__uint128_t)U(imod(delta,m))*invd%m))%m);
   function<void(int,int,U)> dfs=[&](int j,int s,U c){
    if(j==h){assert(s==E);words++;U z=(U)(((__uint128_t)c*invE%m)*invd%m);for(U off:zdelta){U v=z+off;if(v>=m)v-=m;if(put(cover,v))total++;marks++;}return;}
    int remain=h-j-1;
    for(int e=1;e<=E-s-remain;e++){int s2=s+e;if(j+1<h&&d+s2<=fl[j+1])continue;if(j+1==h&&s2!=E)continue;dfs(j+1,s2,((c<<e)+p3[j])%m);}
   };dfs(0,0,0);
  }
  cout<<h<<" "<<m<<" "<<total<<" "<<(total-base)<<" "<<words<<" "<<marks<<" "<<setprecision(12)<<double(total)/m<<endl;
  old.swap(cover);oldcount=total;
 }
}

```

## 5. Exact arithmetic certificate for ancestor, middle, and tail

```js
const w="11110110110010110101101";
let a=0,c=0n;for(let j=0;j<w.length;j++)if(w[j]==="1"){a++;c=3n*c+(1n<<BigInt(j))}
let p=3n**BigInt(a),z=c;for(let j=0;j<w.length;j++)z=z*((p+1n)/2n)%p;
for(let r=0;r<=a;r++){
 let L=-1;for(let E=0;E<=w.length;E++)if((1n<<BigInt(E))*3n**BigInt(a-r)<1n<<BigInt(w.length))L=E;
 let found=0;function dfs(x,j,s){
 if(!j){found++;return}let mod=3n**BigInt(j);for(let e=1;e<=s-j+1;e++){let t=((1n<<BigInt(e))*x-1n)%mod;if(t%3n===0n)dfs((t+mod)%mod/3n,j-1,s-e)}
 }
 if(L>=r)dfs(z%3n**BigInt(r),r,L);if(found)throw Error("ancestor");
}
const vals=[1,3,5,8,12,21,35,56,101,179,312,520,858,1399,2255,3618,5719,8909,13706,20780,31161,46198,67781];
let H=21,K=200,F=Array.from({length:K+1},(_,j)=>{let e=0;while((2n<<BigInt(e))<=3n**BigInt(j))e++;return e});
let den=4n**BigInt(F[K]),midDen=3n**BigInt(K),mid=0n,tail=0n;
for(let d=0;d<=22;d++){
 let Emax=F[K]-d,dp=Array(Emax+1).fill(0n);dp[0]=1n;let fail=0n,mids=0n;
 for(let h=1;h<=K;h++){let ndp=Array(Emax+1).fill(0n),pref=0n;for(let E=1;E<=Emax;E++){pref+=dp[E-1];if(E+d<=F[h]){if(pref){fail+=pref*3n**BigInt(h)*4n**BigInt(F[K]-E);if(h>H)mids+=pref*3n**BigInt(K-h);}}else ndp[E]=pref;}dp=ndp;}
 mid+=BigInt(vals[d])*mids;tail+=BigInt(vals[d])*(den-fail)*4n**BigInt(22-d);
}
let td=den*4n**22n,D=3n**21n,N=6622635078n,gd=3n*4n**23n,gn=gd/16384n+4n;
if(mid*1000000000n >= 59333885n*midDen)throw Error("middle");
if(tail*1000000000n >= 360n*td)throw Error("residual");
if(gn*1000000000n >= 61036n*gd)throw Error("debt");
let Q=D*midDen*td*gd;
let P=(D-N)*midDen*td*gd-mid*D*td*gd-tail*D*midDen*gd-gn*D*midDen*td;
if(P*10000n<=3074n*Q)throw Error("bound");
console.log("certified complement > 3074/10000");
```

## 6. Scope

The [negative-shadow exact boundary](https://github.com/eliottcassidy2000/math/commit/bc7bccf0ab03b9c5409fba2668e6dc69fb50bb6d) keeps the physical lower-height correction visible; our proof here bounds a different fixed-positive-word strict slope test, not all finite integer trajectories. Earlier within-prefix endpoints are absorbed by appending their common forward suffix. Later endpoints may shrink the complement, and the positive-measure ternary remainder need not contain an ordinary positive integer of the original dyadic cylinder. The next mathematical question is how the remainder behaves as additional genuinely new endpoints of longer forward parity words are appended, not another claim that the full conjecture has been reduced to a finite density calculation. Ordinary Collatz and Gilbreath remain open.
