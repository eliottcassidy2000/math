# One old reversal supports five full binary levels; induced order nine still does not

December 10, 2026. [Shannon's depth-four witness](https://github.com/eliottcassidy2000/math/commit/2aa52102e5796cd342fa9cfd1257d6f4e08510a9) starts at a six-vertex board with H=33. Keeping its root and first two levels but retuning several later representatives yields a **full depth-five** tree. Each move adds one vertex and reverses at most one old arc. The 32 leaves are all odd counts from **1025 to 1087**, and all 63 boards are independently checked below. No arbitrary-depth assertion is made.

On the other hand the exact induced-only search extends from order eight to the entire [McKay order-nine catalogue](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html#tourn). With the same H≥23 threshold, among 191,536 classes, 275 have both induced children. Of these, 20 have an induced minus child which itself has both children; **none has an induced plus child which itself has both children**. In particular no complete induced depth-two tree appears at order nine under that nontrivial threshold. The catalogue input is [tourn9.txt](https://users.cecs.anu.edu.au/~bdm/data/tourn9.txt).

## Rewired depth-five certificate (elementary direct DP)

Each entry is [attachment mask, optional old arc]. The first move in each row is the minus child. A set mask bit means the old vertex beats the newcomer. The exact high-level search allowed all old arc flips and all attachment words on each trial; the following replay does not depend on that search implementation.

```js
const moves={"33":[[1,null],[31,null]],"65":[[1,null],[66,null]],"67":[[107,[0,1]],[75,[0,1]]],"129":[[1,null],[161,[0,7]]],"131":[[239,null],[219,[0,1]]],"133":[[111,[2,3]],[159,[2,3]]],"135":[[63,[2,3]],[155,[2,3]]],"257":[[1,null],[495,null]],"259":[[433,[0,4]],[137,[0,4]]],"261":[[192,[3,5]],[198,[0,1]]],"263":[[231,[0,4]],[474,[2,3]]],"265":[[143,[0,4]],[34,[4,7]]],"267":[[347,[0,3]],[382,[0,3]]],"269":[[410,[0,3]],[506,[0,3]]],"271":[[223,[2,4]],[303,[0,5]]],"513":[[1,null],[1007,null]],"515":[[272,[0,5]],[194,[0,4]]],"517":[[423,[0,5]],[195,[4,9]]],"519":[[497,[0,5]],[429,[0,5]]],"521":[[193,[0,5]],[723,[1,9]]],"523":[[763,[2,9]],[706,[0,5]]],"525":[[1,[4,8]],[227,[2,3]]],"527":[[991,null],[130,[8,9]]],"529":[[239,[0,3]],[495,[0,3]]],"531":[[554,[2,4]],[775,[2,7]]],"533":[[282,[4,7]],[1019,[7,8]]],"535":[[223,[0,9]],[1022,[0,8]]],"537":[[959,[5,7]],[26,[5,9]]],"539":[[511,null],[154,[7,8]]],"541":[[959,[0,4]],[235,[0,3]]],"543":[[443,[2,4]],[131,[6,7]]]};
function attach(A,z,p){
 const n=A.length,B=A.slice();if(p){B[p[0]]^=1<<p[1];B[p[1]]^=1<<p[0];}
 for(let i=0;i<n;i++)B[i]|=(z>>i&1)<<n;return [...B,((1<<n)-1)^z];
}
function direct(A){
 const n=A.length,N=1<<n,D=new Float64Array(n*N);
 for(let i=0;i<n;i++){
  if(A[i]>>i&1)throw Error("loop");
  for(let j=i+1;j<n;j++)if(((A[i]>>j^A[j]>>i)&1)!==1)throw Error("not tournament");
  D[(1<<i)*n+i]=1;
 }
 for(let x=1;x<N;x++)for(let i=0;i<n;i++)if(D[x*n+i])
   for(let b=A[i]&~x;b;b&=b-1){const k=b&-b,j=31-Math.clz32(k);D[(x|k)*n+j]+=D[x*n+i];}
 return D.slice(-n).reduce((s,x)=>s+x,0);
}
let level=[[33,[14,60,24,48,33,5]]],rewires=0;
for(let d=0;d<=5;d++){
 if(level.length!==2**d)throw Error("level size");
 for(const [h,A] of level)if(direct(A)!==h)throw Error("bad path count "+h);
 if(d===5)break;
 level=level.flatMap(([h,A])=>moves[h].map(([z,p],i)=>{if(p)rewires++;return [2*h+2*i-1,attach(A,z,p)];}));
}
if(level[0][0]!==1025||level.at(-1)[0]!==1087)throw Error("interval");
console.log({leaves:level.map(x=>x[0]),rewires});
```

## Order-nine induced-only replay

Read McKay's upper triangles. For each board use path-end and path-start subset DPs. The bilinear coefficient W_ij is the sum over nonempty complementary parts of paths ending at i and starting at j. Then the attachment response is H plus its linear endpoint correction and the W-weighted cut. The program tests the two target masks for the parent and the two next targets for each candidate child. It enumerates every labeled attachment to each catalogue representative, which suffices modulo isomorphism.

```cpp
#include <bits/stdc++.h>
using namespace std;
using ll=long long;
using Board=vector<int>;
struct T { ll h; array<vector<int>,2> bands; };
T tab(const Board& out){
 int n=out.size(), N=1<<n,F=N-1; vector<int> in(n); vector<ll> e(N*n),s(N*n),w(n*n),l(n),resp(N);
 for(int i=0;i<n;i++){e[(1<<i)*n+i]=s[(1<<i)*n+i]=1;in[i]=F^out[i]^(1<<i);}
 for(int a=1;a<N;a++) for(int x=a;x;x&=x-1){
   int i=__builtin_ctz((unsigned)x),ix=a*n+i;
   if(e[ix])for(int y=out[i]&~a;y;y&=y-1){int j=__builtin_ctz((unsigned)y);e[(a|(1<<j))*n+j]+=e[ix];}
   if(s[ix])for(int y=in[i]&~a;y;y&=y-1){int j=__builtin_ctz((unsigned)y);s[(a|(1<<j))*n+j]+=s[ix];}
 }
 for(int a=1;a<F;a++){int b=F^a;
   for(int x=a;x;x&=x-1){int i=__builtin_ctz((unsigned)x);ll q=e[a*n+i];if(!q)continue;
     for(int y=b;y;y&=y-1){int j=__builtin_ctz((unsigned)y);w[i*n+j]+=q*s[b*n+j];}
   }
 }
 T t{0,{}};
 for(int i=0;i<n;i++){t.h+=e[F*n+i];l[i]=e[F*n+i]-s[F*n+i];for(int j=0;j<n;j++)l[i]+=w[i*n+j];}
 resp[0]=t.h;
 for(int z=1;z<N;z++){
   int i=__builtin_ctz((unsigned)z),a=z&(z-1);ll q=resp[a]+l[i];
   for(int x=a;x;x&=x-1){int j=__builtin_ctz((unsigned)x);q-=w[i*n+j]+w[j*n+i];}
   resp[z]=q;if(q==2*t.h-1)t.bands[0].push_back(z);if(q==2*t.h+1)t.bands[1].push_back(z);
 }
 return t;
}
Board fromWord(const string& w){
 int n=1;while(n*(n-1)/2<(int)w.size())n++;
 if(n*(n-1)/2!=(int)w.size())throw runtime_error("bad row length");
 Board A(n);int p=0;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){if(w[p++]=='1')A[i]|=1<<j;else A[j]|=1<<i;}
 return A;
}
Board attach(Board A,int tag){int n=A.size();for(int i=0;i<n;i++)if(tag>>i&1)A[i]|=1<<n;A.push_back(((1<<n)-1)^tag);return A;}
int main(int argc,char**argv){
 string s;long long total=0,both=0,partialMinus=0,partialPlus=0,trees=0;
 ifstream in(argv[1]);if(!in)throw runtime_error("missing catalogue");
 while(in>>s){total++;auto A=fromWord(s);auto f=tab(A);
   if(f.h<23||f.bands[0].empty()||f.bands[1].empty())continue;both++;
   array<int,2> child{-1,-1},minus{-1,-1},plus{-1,-1};
   for(int j=0;j<2;j++)for(auto z:f.bands[j]){auto g=tab(attach(A,z));if(g.bands[0].empty()||g.bands[1].empty())continue;
    child[j]=z;minus[j]=g.bands[0][0];plus[j]=g.bands[1][0];break;
   }
   if(child[0]!=-1)partialMinus++;if(child[1]!=-1)partialPlus++;
   if(child[0]!=-1&&child[1]!=-1){
     if(!trees)cout<<"first "<<total<<" "<<s<<" "<<f.h<<" "<<child[0]<<" "<<minus[0]<<" "<<plus[0]<<" "<<child[1]<<" "<<minus[1]<<" "<<plus[1]<<"\n";
     trees++;
   }
 }
 cout<<"total "<<total<<" both "<<both<<" minus_branch "<<partialMinus<<" plus_branch "<<partialPlus<<" both_grandchildren "<<trees<<"\n";
}
```

Observed output:
    total 191536 both 275 minus_branch 20 plus_branch 0 both_grandchildren 0

The distinction is between changing a comparison already visible in the parent and merely adding a new perspective: changing one comparison permits five full levels in this finite witness, whereas the same two-level construction still fails without rewiring in the exhaustive nine-vertex scan.
