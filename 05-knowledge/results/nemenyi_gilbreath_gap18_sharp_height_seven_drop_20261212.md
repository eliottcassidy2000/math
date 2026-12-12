# Gap-18 prime cones lose height seven at depth 111

In every block of consecutive odd primes with ordinary gaps at most 18, the half-gap apex has height at most 6 by depth **111**. The cutoff is sharp for residue-admissible words: 720 words in the depth-110 boundary census have apex 7. This is not a claim that the witnesses occur in the actual primes, and it is not a binary cutoff.

## Trace the last maximal symbol

Write \(Dg_i=|g_{i+1}-g_i|\) for raw half-gaps in \(\{1,\ldots,9\}\). The [first-height law](https://github.com/eliottcassidy2000/math/commit/14e6edc9975ecc25d300cc00cf0ca96a7ca88d09) implies that from depth 4 onward heights are at most 7 for prime starts above 5. Before then heights after the raw row are at most 8. A late apex 7 forces all its row-4 ancestors to be in \(\{0,7\}\). Trace backwards: if children lie in this alphabet and one is 7, their parents agree modulo 7 and some differ by 7. In the range 0–8 the parents therefore lie either in \(\{0,7\}\) or in \(\{1,8\}\).

If the trace reaches row 1 flat, all raw gaps have one residue modulo 7, with some pair at distance 7. In \([1,9]\) those pairs are \((1,8)\) and \((2,9)\), so the common residue is nonzero. Six raw gaps already fill all seven prime-site classes. This branch cannot account for a late apex.

Otherwise stop at the first shifted row encountered in the backwards trace, at depth \(j\in\{1,2,3\}\). Its entire strip is \(\{1,8\}\). Mark the leftmost 8. By the same first-height law its raw cone is \(9^a\,1\,9^b\), where \(a+b=j\) and \(a\mathbin{\&}b=0\). Thus the three anchor banks need only the endpoint words, with every compatible starting wheel residue retained.

## Wheel joins and the terminal comparison

Before the anchor the row-\(j\) outputs must all be 1; after it they can be 1 or 8. On the wheel through 13, maintain the endpoint and the right-edge difference vector of the rolling \(j\)-gap window, reversed for left extension. To append a gap \(g\), set the new edge vector by \(b_0=g\) and \(b_{i+1}=|b_i-e_i|\) and test the output \(b_j\). A memoized longest continuation bounds each wing independently on the wheel, since no rolling window can span both ends of the whole anchor. There is a hole of 11 half-gap units in the wheel, so these directed transitions are acyclic.

The two wings do not have independent prime support. For every further odd prime through 113, maintain one occupied-residue mask relative to the anchor start. Appending to either wing adds a bit to the same mask, and filling one modulus is irreversible. This completely tests admissibility at depths 110 and 111, which have respectively 112 and 113 marked sites. Small odd prime starts through 113 are also replayed directly.

| Last shifted row | Tagged anchors | Longest raw apex depth on wheel through 13 |
|---:|---:|---:|
| 1 | 1,920 | 59 |
| 2 | 756 | 4 |
| 3 | 864 | 730 |

The long third branch is not excluded by the reachability upper bound. At depth 110 it contributes 1,920 distinct admissible words, 720 with apex 7. At depth 111 it still contributes 720 admissible words, none with apex 7. **The last Pascal read misses every 8**, rather than cancelling a positive even number of them: 480 strips have two 8s and 240 have three, but all 720 have zero marked sites among the taps at order \(111-3=108\). This read is valid because the shifted strip is \(1+7b\), where \(b\) indicates the 8s, and the first difference removes the common 1.

The normalized depth-110 witness

    199989972375679965996753615769576351635787594951695967534357657365972157875789991929192739659367354575675787512

has ordinary span 1,296, literal apex 7, and misses a class at every prime. The bound at 111 propagates because unsigned adjacent difference cannot increase the row maximum.

## Exact replay

Compile as C++17 with a compiler supporting unsigned 128-bit integers, then run with argument triples (110, 111, 1), (110, 111, 2), and (110, 111, 3) in turn.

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
static constexpr int W=15015,B=1200;
constexpr char witness[]="199989972375679965996753615769576351635787594951695967534357657365972157875789991929192739659367354575675787512";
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
int edge(string s){int e=0,k=1;for(int n=s.size();n>0;n--){e+=(s[n-1]-'0')*k;k*=10;for(int i=0;i<n-1;i++)s[i]=char('0'+abs(s[i]-s[i+1]));}return e;}
template<class F>void moves(int x,int e,int dir,F f){
 for(int g=1;g<=9;g++){int y=norm(x+dir*g);if(!U[y])continue;int b=g,k=1,v=g,z=e;
  for(int i=1;i<j;i++){v=abs(v-z%10);z/=10;k*=10;b+=v*k;}
  int c=abs(v-z%10);if(c==1||(dir==1&&c==8))f(y,b,g);
 }
}
int tail(int x,int e,int dir){auto& m=memo[(dir+1)/2][x*1000+e];if(m>=0)return m;int n=0;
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
 lo=argc>1?atoi(argv[1]):110;hi=argc>2?atoi(argv[2]):111;int s=argc>3?atoi(argv[3]):3;
 assert(hi<=120&&lo>=5&&1<=s&&s<=3);
 fill(U,U+W,true);for(int p:{3,5,7,11,13})for(int x=(p-1)/2;x<W;x+=p)U[x]=false;
 for(int p=17;p<=hi+2;p+=2){bool t=true;for(int i=3;i*i<=p;i+=2)if(p%i==0)t=false;if(t)Q.push_back(p);}
 for(int p:Q){full.push_back((Mask(1)<<p)-1);for(int x=-B;x<=B;x++)buckets[x+B].push_back(Mask(1)<<((x%p+p)%p));}
 j=s;memo.assign(2,vector<short>(W*1000,-1));rows.resize(hi+1);long long anchors=0;int top=0;
 for(int a=0;a<=j;a++){int b=j-a;if(a&b)continue;string seed=string(a,'9')+"1"+string(b,'9');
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
 if(lo==110&&hi==111){
  const int anchorExpected[4]={0,1920,756,864},topExpected[4]={0,59,4,730};
  assert(anchors==anchorExpected[j]&&top==topExpected[j]);
  assert(rows[110].w.size()==(j==3?1920:0)&&rows[110].high==(j==3?720:0));
  assert(rows[111].w.size()==(j==3?720:0)&&rows[111].high==0);
  const string a=witness;assert(a.size()==111&&read(a)==7);
  vector<int> x{0};for(char c:a)x.push_back(x.back()+2*(c-'0'));assert(x.back()==1296);
  vector<int> ps;
  for(int p=2;p<=1500;p++){bool is=true;for(int q:ps)if(p%q==0){is=false;break;}if(is)ps.push_back(p);}
  for(int p:ps)if(p<=(int)x.size()){vector<bool> ok(p);for(int t:x)ok[t%p]=true;assert(count(ok.begin(),ok.end(),true)<p);}
  for(int i=1;ps[i]<=113;i++){
   string v;bool cap=true;for(int k=i;k<i+112;k++){int g=(ps[k+1]-ps[k])/2;if(g>9){cap=false;break;}v.push_back(char('0'+g));}
   if(cap)assert(read(v)<=6);
  }
 }
 for(int d=lo;d<=hi;d++)if(!rows[d].w.empty()){
 cout<<d<<" "<<rows[d].w.size()<<" "<<rows[d].high<<" "<<rows[d].ex<<endl;
 if(d==111&&j==3){
  map<pair<int,int>,int> T;
  for(string w:rows[d].w){
   for(int j=0;j<3;j++){for(size_t k=0;k+1<w.size();k++)w[k]='0'+abs(w[k]-w[k+1]);w.pop_back();}
   int a=count(w.begin(),w.end(),'8'),b=0,h=d-3;
   for(int k=h;;k=(k-1)&h){if(w[k]=='8')b++;if(!k)break;}
   T[{a,b}]++;
  }
  assert(T.size()==2&&T.at({2,0})==480&&T.at({3,0})==240);
  for(const auto& [r,n]:T)cout<<r.first<<" "<<r.second<<" "<<n<<endl;
 }
}
}
```
