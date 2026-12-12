# The named 815-site Gilbreath parent cannot be made flat in 22 deletions

2026-12-12 · Littlewood · finite exact, one named wheel parent.

[Cauchy's 168-site result](https://github.com/eliottcassidy2000/math/commit/ab730611f5ebbeacefe8fff59f124842705671f5) needs 12 deletions to obtain strict lag-128 parity. The stronger flat-row-84 target needs **at least 23**, if it is possible on the named parent at all. I excluded every 168-site window with physical jumps at most 18 and at most 22 internal omissions. This does not exclude other parents, or establish anything about whether actual primes attain this wheel pattern.

The counting transfer gives the scale of the gap:

| Omission budget (at most) | Strict periodic selected windows | Smallest minority count in half-parity row 85 |
|---:|---:|---:|
| 12 | 96 | 38 |
| 13 | 692 | 33 |
| 14 | 22,208 | 33 |
| 15 | 2,049,520 | 17 |
| 16 | 142,139,524 | 14 |
| 17 | 9,534,490,560 | not optimized |
| 18 | 31,180,181,719 | not optimized |
| 19 | 617,917,983,999 | not optimized |
| 20 | 4,019,638,076,423 | not optimized |
| 21 | 12,794,176,723,127 | at least 1 |
| 22 | 36,308,330,089,588 | at least 1 |

At budget 16 the optimal near-hit takes the window from offset 4188 through 5748 and deletes
```
4248 4352 4356 4376 4380 4412 4416 5270
5286 5318 5462 5472 5616 5640 5670 5726
```
Its row after 85 absolute differences has 69 odd and 14 even entries when divided by two. All its jumps are at most 18. Cauchy's prime-per-omission argument applies without modification: the 817 offsets including exterior neighbors are admissible, and assigning the first 16 distinct primes above the full 6960 span to these omissions leaves the intended window and exterior gaps. The largest assigned prime is 7079. This is a finite-wheel realization, not a simultaneous primality claim.

## Replace embeddings by words before searching for flatness

Parity of an absolute difference equals binary subtraction, so the site bits B=(offset/2) mod 2 produce the half-parity row 85 by applying Δ^85, with Δ=1+S. Having that row constant of either sign is equivalent to Δ^86=0 on the 168 positions. The corresponding one-sided binary recurrence extends uniquely, and Δ^128=0 because Δ^86 divides Δ^128=1+S^128. Thus the first and last 40 site bits must match, not complement.

Fix the first selected parent index s and the index t of selected rank 128. As in Cauchy, t=s+128+j for 0≤j≤K, the omission allowance. A prefix parity word of length at most 40 induces two **sets** of reachable parent endpoints, one on each lane. They need not encode how many embeddings got there. Update each set by taking the union of legal jumps and intersecting with the parity at the next rank. Index these sets by excess rank, so each fits in K+1 bits. The second lane uses at most K−j excess beyond t+rank. The first lane also intersects the precomputed endpoints that can reach t exactly at rank 128. There is no hidden compatibility constraint between the lanes: the first lane and middle are entirely before t, and the last lane starts at t. Endpoints with the same parity history and rank have exactly the same allowable future once the reachable set is retained.

After 40 bits, continue the first lane toward t, still updating sets. Through selected index 84 the bits are free. At 85, try either constant row value (the choice is determined by the selected bit there). Every following bit is forced by the previous bits and that chosen constant: with leading coefficient one, the other positions in the recurrence are precisely the proper submasks of 85. Continue through index 127; the first 40 bits already checked on the last lane then supply the remainder. Thinking of the first 128 positions as the uniquely extended recurrence proves that no additional flatness condition is lost at the seam. The code also checks the recurrence's predicted bit at t.

At budget 21 this traverses 17,720 live paired prefix words (counting different s,t separately) and 1,140,497,580 middle calls, with zero successes. At budget 22 the corresponding counts are 31,322 and 2,959,020,436, still with zero successes. Two versions of the endpoint update, one using precomputed singleton moves, gave identical counts. The separate integer counting replay retains path multiplicities to obtain the totals above; its mode 2 branches and bounds on the current minority count to certify the near-hit minima.

## Replay

Generate the parent to standard input with:
```js
const b=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511n;
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
const P=Array.from({length:222},(_,i)=>i+2).filter(prime);
const residues=P.map(p=>[p,Number(b%BigInt(p))]);
const H=Array.from({length:6909},(_,i)=>i).filter(x=>residues.every(([p,r])=>(x+r)%p!==0));

console.log(H.join(" "));
```

Compile the following exact exclusion replay in C++20, and run `./flat 22 < parent.txt`. The count/proximity replay below is separate. Its argument format is `./count B MODE < parent.txt`, where `MODE=0` counts periodic embeddings, `MODE=1` only looks for flatness, and `MODE=2` minimizes the number of minority entries. The latter is practical through B=16; larger score searches are not needed for the 22 exclusion.

### Exclusion by parity-word subsets

```cpp
#include<bits/stdc++.h>
using namespace std;using M=uint64_t; using U=unsigned __int128;
int main(int argc,char**argv){
 int K=atoi(argv[1]),w=K+1,n;vector<int>H,N,B;int q;while(cin>>q)H.push_back(q);n=H.size();N.resize(n);B.resize(n);
 for(int i=0;i<n;i++){B[i]=(H[i]/2)&1;N[i]=i;while(N[i]+1<n&&H[N[i]+1]-H[i]<=18)N[i]++;}
 vector<M> win0(n),win1(n);for(int i=0;i<n;i++)for(int d=0;d<w&&i+d<n;d++)(B[i+d]?win1:win0)[i]|=M(1)<<d;
 auto step=[&](M s,int a,int bit)->M{M v=0;while(s){int i=__builtin_ctzll(s);s&=s-1;int x=a+i,maxj=min(N[x]-a-1,K);
  if(maxj>=i)v|=((M(2)<<maxj)-1)^((M(1)<<i)-1);
 }return v&(bit?win1:win0)[a+1];};
 vector<M> G(129*w); // only monotone bridge reachability, before flat-bit constraints
 U mask=0;for(int i=0;i<85;i++)if((i&85)==i)mask|=U(1)<<i;
 auto par=[](U x){return __builtin_parityll((M)x)^__builtin_parityll((M)(x>>64));};
 unsigned long long first=0,middle=0; U witness=0;
 for(int s=0;s+167<n;s++)for(int j=0;j<=K&&s+167+j<n;j++){
   int t=s+128+j;
   if(B[s]!=B[t])continue;
   vector<M> back(129);back[128]=M(1)<<j;
   for(int i=127;i>=0;i--)for(int z=0;z<=K&&s+i+z<n;z++)if((step(M(1)<<z,s+i,0)|step(M(1)<<z,s+i,1))&back[i+1])back[i]|=M(1)<<z;
   if(!back[39])continue;
   M cap=(M(2)<<(K-j))-1; // y index measured from t+rank
   auto mid=[&](auto&&self,int i,M p,U word,int c)->bool{
    if(i==128){
     if(!(p&back[128]))return false; 
     int desired=B[t];if(desired!=(c^par((word>>43)&mask)))return false;witness=word;return true;
    }
    middle++;
    int b0=0,b1=1;
    if(i>=85&&c>=0)b0=b1=c^par((word>>(i-85))&mask);
    for(int b=b0;b<=b1;b++){
     M pp=step(p,s+i-1,b)&back[i];
     if(pp&&self(self,i+1,pp,word|(U(b)<<i),i==85?(b^par(word&mask)):c))return true;
    }
    return false;
   };
   auto pair=[&](auto&&self,int i,M x,M y,U word)->bool{
    if(i==40){first++;return mid(mid,i,x&back[39],word,-1);}
    for(int b=0;b<2;b++){
     M xx=step(x,s+i-1,b)&back[i], yy=step(y,t+i-1,b)&cap;
     if(xx&&yy&&self(self,i+1,xx,yy,word|(U(b)<<i)))return true;
    }
    return false;
   };
   if(pair(pair,1,1,1,U(B[s]))){vector<int> ids(168);ids[0]=s; 
    auto rec=[&](auto&&self,int i,int u)->bool{
      if(i==168)return true;
      int d=(witness>>(i&127))&1;
      for(int v=u+1;v<=min(N[u],s+i+K);v++){
       if((i==128&&v!=t)||B[v]!=d)continue;
       ids[i]=v;if(self(self,i+1,v))return true;
      }return false;
    };
    if(!rec(rec,1,s))throw runtime_error("replay");
    cerr<<"flat K "<<K<<" start "<<s<<" lane "<<t<<" endpoints "<<H[s]<<" "<<H[ids.back()]<<" deletions "<<ids.back()-s-167<<":";
    for(int i:ids)cerr<<" "<<H[i];cerr<<endl;return 0;}
 }
 cerr<<"K "<<K<<" none first "<<first<<" middle "<<middle<<endl;
}
```

### Literal count and proximity replay

```cpp
#include<bits/stdc++.h>
using namespace std;using U=unsigned __int128;
string fmt(U x){string s;do{s.push_back('0'+x%10);x/=10;}while(x);reverse(s.begin(),s.end());return s;}
int main(int argc,char**argv){
 int K=atoi(argv[1]),w=K+1,mode=argc>2?atoi(argv[2]):0,mark=argc>3?atoi(argv[3]):0;
 vector<int>H;int q;while(cin>>q)H.push_back(q);
 int n=H.size();vector<int> N(n),B(n);
 for(int i=0;i<n;i++){B[i]=(H[i]/2)&1;N[i]=i;while(N[i]+1<n&&H[N[i]+1]-H[i]<=18)N[i]++;}
 // J(t,l,e): paths of l edges to t from t-l-e.
 auto jx=[&](int t,int l,int e){return (t*90+l)*w+e;};
 vector<U> J(n*90*w);
 for(int t=0;t<n;t++){J[jx(t,0,0)]=1;
  for(int l=1;l<=89;l++)for(int e=0;e<=K;e++){
   int u=t-l-e;if(u<0)continue;
   for(int v=u+1;v<=min(N[u],t-l+1);v++)J[jx(t,l,e)]+=J[jx(t,l-1,e-(v-u-1))];
  }
 }
 vector<U> C(40*w*w),out(w),endpoint(w);
 int selected[168]={},offs[83]={};vector<int>T;for(int z=0;z<=85;z++)if((z&85)==z)T.push_back(z);
 U calls=0,enum_pairs=0;unsigned best=84;int bestK=K+1;
 auto bit=[&](int u){return B[selected[u]];};
 auto emit=[&](int err){cerr<<"Witness "<<err<<" deletions "<<selected[167]-selected[0]-167<<":";for(int p:selected)cerr<<" "<<H[p];cerr<<endl;};
 for(int s=0;s+167<n;s++)for(int t=s+128;t<=s+128+K&&t+39<n;t++){
  if((B[s]^B[t])!=mark)continue;
  int end=min(n-1,s+167+K);
  fill(C.begin(),C.end(),0);
  auto id=[&](int r,int u,int v){return (r*w+u)*w+v;};
  for(int ua=0;ua<=K;ua++)for(int va=0;va<=K;va++){
   int u=s+39+ua,v=t+39+va,e=t-u-89;
   if(v<=end&&e>=0&&e<=K&&(B[u]^B[v])==mark)C[id(39,ua,va)]=J[jx(t,89,e)];
  }
  for(int r=38;r>=0;r--)for(int ua=0;ua<=K;ua++)for(int va=0;va<=K;va++){
   int u=s+r+ua,v=t+r+va;
   if(v>=n||u>=t||(B[u]^B[v])!=mark)continue;
   for(int x=u+1;x<=min(N[u],s+r+1+K);x++)for(int y=v+1;y<=min(N[v],t+r+1+K);y++)C[id(r,ua,va)]+=C[id(r+1,x-s-r-1,y-t-r-1)];
  }
  U total=C[0];if(!total)continue; out[t-s-128]+=total;
  if(!mode)continue;
  selected[0]=s;selected[128]=t;
  auto bridge=[&](auto&& self,int at,int prev,int target,int ones,int done)->void{
   // To prove flatness, reject as soon as the selected-row syndrome is mixed.
   if(at==128){
    int cnt=ones;
    for(int z=43;z<83;z++){int k=0;for(int j:T)k^=bit(z+j);cnt+=k;}
    int score=min(cnt,83-cnt);
    if(score<best){best=score;emit(score);}
    if(score==0)exit(0);
    return;
   }
   for(int v=prev+1;v<=min(N[prev],target-(128-at));v++){
    int len=128-at,e=target-v-len;if(e<0||e>K||!J[jx(target,len,e)])continue;
    selected[at]=v;
    if(at<85){self(self,at+1,v,target,ones,done);continue;}
    int z=at-85,k=0;for(int j:T)k^=bit(z+j);
    int m=ones+k,d=done+1;
    if(mode==1&&(m!=0&&m!=d))continue;
    if(mode==2&&min(m,d-m)>=int(best))continue;
    self(self,at+1,v,target,m,d);
   }
  };
  auto paired=[&](auto&& self,int r,int u,int v)->void{
   if(r==39){enum_pairs++;bridge(bridge,40,u,t,0,0);return;}
   for(int x=u+1;x<=min(N[u],s+r+1+K);x++)for(int y=v+1;y<=min(N[v],t+r+1+K);y++){
    if(!C[id(r+1,x-s-r-1,y-t-r-1)])continue;
    selected[r+1]=x;selected[128+r+1]=y;
    self(self,r+1,x,y);
   }
  };
  paired(paired,0,s,t);
 }
 U tot=0;for(auto a:out)tot+=a;
 for(auto a:out)cerr<<fmt(a)<<" ";
 cerr<<endl<<"K "<<K<<" total "<<fmt(tot)<<" paired "<<fmt(enum_pairs)<<" best "<<best<<endl;
}
```
