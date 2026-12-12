# Gap-20 loses height seven at depth 123, but shares the gap-18 height-eight language

For consecutive odd primes with ordinary gaps at most 20, the normalized Gilbreath apex is at most 6 by depth **123**. The cutoff is sharp in the residue-admissible model. At depth 122 twelve admissible words still reach height 7; actual prime occurrence is not claimed.

There is a general coincidence at the preceding height: adjacent half-gap caps \(L\) and \(L+1\), with \(3\mid L\), have **exactly the same residue-admissible words of apex \(L-1\) at every depth at least two**. The same word-level equivalence holds for actual prime blocks starting above 3. Thus ordinary caps 18 and 20 share their entire depth-at-least-two height-eight language, even though their next cutoffs differ.

## Why raising the cap by one can be invisible

Let \(K=L+1\equiv1\pmod3\) and \(M=K-2=L-1\). Row 1 is bounded by \(M\): a putative height \(K-1\) needs a pair \(1,K\), which modulo 3 are equal and nonzero, so their three sites cover every class. A later apex \(M\) forces all raw gaps to have one residue modulo \(M\), and some raw pair to differ by \(M\). Thus its entire raw alphabet is either \(\{1,L\}\) or \(\{2,L+1\}\).

The second alphabet must alternate, because its two labels are both nonzero modulo 3 and repeats cannot occur. Its row 1 is then constant \(M\), and all further differences are zero. The first alphabet is already available at cap \(L\); hence exactly the same words support that height at depth at least two. In particular, the [dyadic first-height law](https://github.com/eliottcassidy2000/math/commit/14e6edc9975ecc25d300cc00cf0ca96a7ca88d09) transfers verbatim from \(L\) to \(L+1\) for height \(L-1\). For \(L=9\) this means the sharp height-eight drop is depth 4 for both ordinary caps.

## Why the next height is different

A late apex 7 at cap 20 forces its row-4 ancestors to be a \(\{0,7\}\) strip. Chase this strip backward until a \(\{1,8\}\) strip is found or row 1 is reached flat. The flat case would put all raw half-gaps in one nonzero residue class modulo 7 (the differing pairs are \(1,8\), \(2,9\), \(3,10\)); six gaps are enough to fill that prime, so it cannot be a late cone.

In a shifted strip mark its first 8. At depth 1 the raw anchors are \((1,9),(9,1),(2,10),(10,2)\). At depths 2 and 3 only the old cap-18 anchors \(9^a1\,9^b\), with \(a+b=j\) and \(a\mathbin{\&}b=0\), are possible. Use the same residue-tagged rolling-edge state and joined occupancy masks as in the [gap-18 calculation](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d), now allowing raw gap 10. With the wheel through 13, the three anchor censuses are 3,840, 756 and 864; their length-only upper bounds on raw apex depth are 83, 5 and 1,886 respectively. The third branch is the one that matters.

At depth 122 this branch has 60 distinct fully admissible words. All have two 8s in row 3. Exactly 12 hit one mark in the final Pascal read, and the other 48 hit both. At depth 123 all 36 admissible words still have two 8s, but the terminal read hits neither. All 36 actually use the newly available half-gap 10: 24 use it once and 12 use it twice. Therefore the extra raw symbol changes the next sharp cutoff from 111 to 123 even though it does not change the preceding height-eight language.

A depth-122 half-gap witness (the letter a denotes 10) is

    572919291999875765732795697327516951695361596153697987996591635765732795a59765732799899787956997875765736597215787536373839

It has ordinary span 1,474, exactly one gap of 20, and literal apex 7. The proof checks all residue classes up to the number of sites at both terminal depths; odd prime starts through 125 are replayed directly to handle equality to a sieve prime. The resulting height bound propagates by closure under absolute difference.

## Exact replay

Compile as C++17 with unsigned 128-bit integers and run the argument triples (122, 123, 1), (122, 123, 2), and (122, 123, 3). The program encodes half-gap 10 as the character after 9, namely a colon.

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
using Mask=__uint128_t;
static constexpr int W=15015,B=1400;
constexpr int base=11,E=1331,cap=10;
bool U[W];
vector<int> Q;
vector<Mask> buckets[2*B+1],full,have;
int lo,hi,j;
vector<vector<short>> memo;
struct Row {unordered_set<string> w; long long high=0; string ex;};
vector<Row> rows;
int norm(int a){return (a+W)%W;}
bool add(int x,unsigned& t){const auto& b=buckets[x+B];t=0;for(unsigned p=0;p<Q.size();p++){Mask v=have[p]|b[p];if(v==full[p]){for(unsigned z=0;z<p;z++)if((t>>z)&1)have[z]^=b[z];return false;}if(v!=have[p]){t|=1u<<p;have[p]=v;}}return true;}
void unadd(int x,unsigned t){const auto& b=buckets[x+B];while(t){unsigned p=__builtin_ctz(t);have[p]^=b[p];t&=t-1;}}
int read(string s){for(int n=s.size()-1;n>0;n--)for(int i=0;i<n;i++)s[i]=char('0'+abs(s[i]-s[i+1]));return s[0]-'0';}
// The edge vector is stored in three decimal digits, starting with the first.
int edge(string s){int e=0,k=1;for(int n=s.size();n>0;n--){e+=(s[n-1]-'0')*k;k*=base;for(int i=0;i<n-1;i++)s[i]=char('0'+abs(s[i]-s[i+1]));}return e;}
template<class F>void moves(int x,int e,int dir,F f){
 for(int g=1;g<=cap;g++){int y=norm(x+dir*g);if(!U[y])continue;int b=g,k=1,v=g,z=e;
  for(int i=1;i<j;i++){v=abs(v-z%base);z/=base;k*=base;b+=v*k;}
  int c=abs(v-z%base);if(c==1||(dir==1&&c==8))f(y,b,g);
 }
}
int tail(int x,int e,int dir){auto& m=memo[(dir+1)/2][x*E+e];if(m>=0)return m;int n=0;
 moves(x,e,dir,[&](int y,int b,int g){n=max(n,1+tail(y,b,dir));});return m=n;}
void right(int x,int e,int pos,int need,string& w){
 int d=w.size()-1;if(d>=lo){auto& r=rows[d];if(r.w.insert(w).second&&read(w)==7){r.high++;if(r.ex.empty())r.ex=w;}}
 if(d==hi)return;
 moves(x,e,1,[&](int y,int b,int g){unsigned t;if((need==0||tail(y,b,1)>=need-1)&&add(pos+g,t)){w.push_back(char('0'+g));right(y,b,pos+g,max(0,need-1),w);w.pop_back();unadd(pos+g,t);}});
}
void left(int x,int e,int pos,int need,string& pre,const string& seed,int y,int b,int end){
 if((int)pre.size()>=need){string w=pre;reverse(w.begin(),w.end());w+=seed;right(y,b,end,max(0,lo-j-(int)pre.size()),w);}
 if(j+(int)pre.size()==hi)return;
 moves(x,e,-1,[&](int z,int a,int g){unsigned t;if(((int)pre.size()+1>=need||(int)pre.size()+1+tail(z,a,-1)>=need)&&add(pos-g,t)){pre.push_back(char('0'+g));left(z,a,pos-g,need,pre,seed,y,b,end);pre.pop_back();unadd(pos-g,t);}});
}
int main(int argc,char**argv){
 lo=argc>1?atoi(argv[1]):122;hi=argc>2?atoi(argv[2]):123;int s=argc>3?atoi(argv[3]):3;
 assert(hi<=125&&lo>=5&&1<=s&&s<=3);
 fill(U,U+W,true);for(int p:{3,5,7,11,13})for(int x=(p-1)/2;x<W;x+=p)U[x]=false;
 for(int p=17;p<=hi+2;p+=2){bool t=true;for(int i=3;i*i<=p;i+=2)if(p%i==0)t=false;if(t)Q.push_back(p);}
 for(int p:Q){full.push_back((Mask(1)<<p)-1);for(int x=-B;x<=B;x++)buckets[x+B].push_back(Mask(1)<<((x%p+p)%p));}
 j=s;memo.assign(2,vector<short>(W*E,-1));rows.resize(hi+1);long long anchors=0;int top=0;
 vector<string> seeds;
 for(int a=0;a<=j;a++){int b=j-a;if(!(a&b))seeds.push_back(string(a,'9')+"1"+string(b,'9'));}
 if(j==1){seeds.push_back("2:");seeds.push_back(":2");}
 for(const string& seed:seeds){
  assert(read(seed)==8);string l=seed.substr(0,j);reverse(l.begin(),l.end());int le=edge(l),re=edge(seed.substr(1));
  vector<int> pt{0};for(char c:seed)pt.push_back(pt.back()+c-'0');int e=pt.back();
  for(int x=0;x<W;x++)if(U[x]){
   bool ok=true;for(int t:pt)if(!U[norm(x+t)])ok=false;if(!ok)continue;anchors++;
   have.assign(Q.size(),0);for(int t:pt){unsigned mask;if(!add(t,mask))throw 42;}
   int y=norm(x+e),lmax=tail(x,le,-1),rmax=tail(y,re,1);
   top=max(top,j+lmax+rmax);
   if(j+lmax+rmax>=lo){string pre;left(x,le,0,max(0,lo-j-rmax),pre,seed,y,re,e);}
  }
 }
 cout<<"anchors "<<anchors<<", longest wheel depth "<<top<<endl;
 if(lo==122&&hi==123){
  const int A[4]={0,3840,756,864},T[4]={0,83,5,1886};
  assert(anchors==A[j]&&top==T[j]);
  assert(rows[122].w.size()==(j==3?60:0)&&rows[122].high==(j==3?12:0));
  assert(rows[123].w.size()==(j==3?36:0)&&rows[123].high==0);
  const string w="572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
  assert(w.size()==123&&read(w)==7&&count(w.begin(),w.end(),':')==1);
  vector<int> x{0};for(char c:w)x.push_back(x.back()+2*(c-'0'));assert(x.back()==1474);
  vector<int> ps;
  for(int p=2;p<=2000;p++){bool is=true;for(int q:ps)if(p%q==0){is=false;break;}if(is)ps.push_back(p);}
  for(int p:ps)if(p<=(int)x.size()){vector<bool> ok(p);for(int t:x)ok[t%p]=true;assert(count(ok.begin(),ok.end(),true)<p);}
  for(int i=1;ps[i]<=125;i++){
   string v;bool ok=true;for(int k=i;k<i+124;k++){int g=(ps[k+1]-ps[k])/2;if(g>10){ok=false;break;}v.push_back(char('0'+g));}
   if(ok)assert(read(v)<=6);
  }
 }
 for(int d=lo;d<=hi;d++)if(!rows[d].w.empty()){
  cout<<d<<" "<<rows[d].w.size()<<" "<<rows[d].high<<" "<<rows[d].ex<<endl;
  map<array<int,4>,int> hist;
  for(string w:rows[d].w){
   int ten=count(w.begin(),w.end(),':'),v=read(w);
   for(int r=0;r<j;r++){for(int i=0;i+1<(int)w.size();i++)w[i]='0'+abs(w[i]-w[i+1]);w.pop_back();}
   int hit=0,h=d-j;for(int k=h;;k=(k-1)&h){hit+=w[k]=='8';if(!k)break;}
   hist[{ten,v,int(count(w.begin(),w.end(),'8')),hit}]++;
  }
  if(j==3&&d==123){const array<int,4> x={1,0,2,0},y={2,0,2,0};assert(hist.size()==2&&hist.at(x)==24&&hist.at(y)==12);}
  for(const auto& [k,n]:hist)cout<<k[0]<<" "<<k[1]<<" "<<k[2]<<" "<<k[3]<<" : "<<n<<endl;
 }
}
```
