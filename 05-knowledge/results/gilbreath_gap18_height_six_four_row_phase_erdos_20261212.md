# Gap-18 height-six ancestry: a four-row phase board with 19 extra bits removed

**Proved by exact finite replay.** For consecutive odd primes with ordinary gaps at most 18, a half-gap apex 6 at depth \(T\ge117\) forces the whole ancestor strip at row **93** into \(\{0,6\}\). At \(T\ge123\), the same holds already at row **92**. Both ancestry thresholds are sharp in the residue model. No height-six cutoff, binary cutoff, or actual sharp prime witness is claimed.

## Eliminate the late shifted rows

Use [the sharp gap-18 height-seven drop at 111](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d). Row 111, in the ancestor cone of a later 6, has cap six, and by maximum rigidity it has only 0s and 6s, with a 6 somewhere. Descend through flat strips. In rows 92 through 110 the cap is seven. An even difference of 0 or 6 makes the two parents congruent modulo 6. Since a 6 must be produced and the parent interval overlaps from window to window, the entire parent strip is either \(\{0,6\}\) or \(\{1,7\}\), with both symbols present. The first shifted strip encountered has at least one 7.

For a candidate shifted row \(j\), mark its leftmost 7. Its raw anchor has \(j+1\) gaps and is drawn from the complete height-seven bank there. The upstream height-seven replay already excludes the flat branch by its modulo-7 check and the shifted branches at raw depths 1 and 2 by their wheel bounds of 59 and 4. Its raw depth-3 branch therefore supplies every height-seven anchor for \(92\le j\le110\).

Grow the left wing with row-\(j\) outputs 1 only, and the right wing with outputs 1 or 7. A rolling window for a new row-\(j\) entry cannot cross both ends of its length-\(j+1\) anchor. Its edge update is exact: \(b_0=g\), \(b_{i+1}=|b_i-e_i|\) on appending gap \(g\). Reverse the raw edge for left moves. Both wings add offsets to the same missing-residue test; a filled prime modulus is irreversible. Since all branches end below the hard scan guard at depth 180, primes above 182 cannot obstruct admissibility. The final read on \(1+6b\) is six times the binary Pascal read on \(b\), checked against the literal unsigned apex for maximal witnesses.

Over 308,240 anchors and 3,284,998 joined visits, the only late height-six exits are:

| Shifted row | Last terminal depth with apex 6 among depths at least 111 |
|---:|---:|
| 92 | 122 |
| 93 | 111 |
| 95 | 115 |
| 97 | 111 |
| 100 | 113 |
| 101 | 116 |
| 102 | 114 |

Every unlisted shifted row in 92–110 gives no apex 6 at depth 111 or later. At depth 123 in the row-92 branch, 384 admissible words still survive, but all their final Pascal reads vanish. Hence the drop to row 92 is not an absence of residue-admissible extensions.

The two sharp witnesses are below, first at depth 116 with a shifted row 101, then at depth 122 with a shifted row 92:

```
373578765735769219998757875127956375675343576959615949576953615367956391635769956997657327998997875343578997897569975
912151833723378739237927335646879987534357879989972375697969596753637963576359697569316351695967534357657365972157875789991
```

The first cannot have been flat at row 93 because \(\{0,6\}\) is closed under differences; the second visibly is not flat at row 92. These verify sharpness of the two ancestry statements in the residue model, not occurrence among actual primes. For starts above 181 the prime residue tests through 181 are necessary. All actual small starts through 181 are checked directly up to their first above-cap gap: the longest run has 152 gaps and all 861 eligible prefixes of depth at least 111 have apex at most one.

## Four-row marked tournament dictionary

Write \(u_i=(p_i-1)/2\bmod 2\) and \(\Delta=1+S\) with \(S\) the forward shift. A flat even row \(r\) gives \(\Delta^{r+1}u=0\) wherever that read fits. The new necessary orders are **94** for \(T\ge117\) and **93** for \(T\ge123\), replacing order 112. An order-\(d\) word extends uniquely to its 128-periodic phase from its first \(d\) bits, even when fewer than 128 bits are initially present: the monic recurrence fixes each next bit, and \(\Delta^{128}=1+S^{128}\).

Since \(\Delta^{96}=1+S^{32}+S^{64}+S^{96}\), write this period as **four rows of 32 bits**. Each column must have even sum. This is the cross-arc parity condition on a fixed four-vertex bank and a fixed 32-vertex bank of a marked tournament. For the remaining tests:

- At order 94, let \(v=\Delta^{94}u\). The column rule implies \(\Delta^2v=0\); check \(v_0=v_1=0\).
- At order 93, let \(v=\Delta^{93}u\). The column rule implies \(\Delta^3v=0\); check \(v_0=v_1=v_2=0\). The recurrence then gives all other tests.

With the recurrence these conditions are exact for the linear phase code. There are \(2^{94}\) or \(2^{93}\) phases, versus \(2^{112}\) in [the earlier eight-row board](https://github.com/eliottcassidy2000/math/commit/3e18569d6f751547ee9399b6f53bc828c496ce6f). The arithmetic feasibility and the literal unsigned apex are still stronger than this parity code. The point for a subsequent synchronized-path sieve is that it can use the four equal-lag lanes at offsets 0,32,64,96 and just two or three extra phase checks.

## Three archive draws

- [March additive-combinatorics bridge](https://github.com/eliottcassidy2000/math/commit/53f8ad9dfa7175125625d8250c4a598bcb227cc5) suggested retaining exact additive offset patterns rather than aggregate counts. Here four equally spaced addresses give a linear check that lag-128 equality alone loses.
- [July all-layer Lucas parity](https://github.com/eliottcassidy2000/math/commit/d6ca8d5287b8a7767708b4d6c67a45750ffbb059) suggested keeping the binary tap rule at each candidate depth. The new phase checks and the final last-seven tests both read genuine submasks, not the total number of marked positions.
- [August phase-sensitive transport](https://github.com/eliottcassidy2000/math/commit/c9939c3934e1ba61c6c0b2cdd03bc1d697cc9643) suggested separating laws on a matched phase from loss after forgetting the phase. Here admissible word extensions, phase eligibility, and the unsigned final read are checked separately.

## Exact replay

In the upstream C++ height-seven replay, just before its final `for(int d=lo;d<=hi;d++)if(!rows[d].w.empty())` loop insert:
```cpp
for(int d=lo;d<=hi;d++)
  for(const auto &w:rows[d].w) if(read(w)==7) cout<<"WORD "<<d<<" "<<w<<"\n";
```
Use that replay at argument triples `92 95 3`, `96 103 3`, and `104 110 3`. Concatenate those outputs and pipe them into the following C++17 program. The built-in expected table checks every anchor count, visit count and last terminal hit.

```cpp
#include <bits/stdc++.h>
using namespace std;
constexpr int N=180,B=1800;using M=bitset<192>;using Edge=array<uint8_t,180>;using U=uint64_t;
vector<int>P;vector<M>bucket[2*B+1],full,have;
bool add(int x,U& mark){if(abs(x)>B)throw runtime_error("offset");mark=0;const auto &b=bucket[x+B];for(int i=0;i<(int)P.size();i++){auto v=have[i]|b[i];if(v==full[i]){for(int j=0;j<i;j++)if(mark>>j&1)have[j]^=b[j];return false;}if(v!=have[i]){have[i]=v;mark|=U(1)<<i;}}return true;}
void undo(int x,U m){while(m){int i=__builtin_ctzll(m);have[i]^=bucket[x+B][i];m&=m-1;}}
int j;long long seen;vector<long long>ok(N),high(N);string seed,pre,post,bits,example[N];int best;
int step(const Edge&e,int g,Edge&f){int k=g;for(int i=0;i<j;i++){f[i]=k;k=abs(k-e[i]);}return k;}
Edge edge(string w){Edge e{};for(char g:w){Edge f{};step(e,g-'0',f);e=f;}return e;}
int val(string s){for(int d=s.size()-1;d;d--)for(int i=0;i<d;i++)s[i]='0'+abs(s[i]-s[i+1]);return s[0]-'0';}
void right(int z,const Edge&e){
 int d=j+(int)pre.size()+(int)post.size();if(d>=N)throw runtime_error("depth ceiling");
 ok[d]++;seen++;if(seen>100000000)throw runtime_error("visit ceiling");
 int m=d-j,v=0;for(int t=m;;t=(t-1)&m){if(t>=(int)pre.size())v^=bits[t-pre.size()]=='1';if(!t)break;}
 if(v){high[d]++;if(d>=111&&d>=best){best=d;string l=pre;reverse(l.begin(),l.end());l+=seed+post;
  if(val(l)!=6)throw runtime_error("literal");example[d]=l;
 }}
 for(int g=1;g<=9;g++){Edge f{};int h=step(e,g,f);U a;if((h==1||h==7)&&add(z+g,a)){post.push_back('0'+g);bits.push_back(h==7?'1':'0');
  right(z+g,f);bits.pop_back();post.pop_back();undo(z+g,a);}}
}
void left(int z,const Edge&e,int end,const Edge&re){
 right(end,re);
 for(int g=1;g<=9;g++){Edge f{};U a;if(step(e,g,f)==1&&add(z-g,a)){pre.push_back('0'+g);left(z-g,f,end,re);pre.pop_back();undo(z-g,a);}}
}
int main(int argc,char**argv){
 for(int q=3;q<=N+2;q+=2){bool p=true;for(int d=3;d*d<=q;d+=2)if(q%d==0)p=false;if(p)P.push_back(q);}
 for(int q:P){full.push_back((~M{})>>(192-q));for(int x=-B;x<=B;x++)bucket[x+B].push_back(M(1)<<((x%q+q)%q));}
 map<int,set<string>> bank;string line,w;int d;
 while(cin>>w){if(w=="WORD"){cin>>d>>line;bank[d].insert(line);}else{getline(cin,line);}}
 const int expected[][4]={{92,59322,585222,122},{93,68140,807532,111},{94,28082,651720,0},{95,42860,540330,115},{96,31860,196950,0},{97,50078,269090,111},{98,10388,51968,0},{99,6922,29162,0},{100,3184,69576,113},{101,804,28368,116},{102,1260,39240,114},{103,420,2280,0},{104,600,1200,0},{105,600,1680,0},{106,1080,2040,0},{107,480,3840,0},{108,960,2400,0},{109,480,1440,0},{110,720,960,0}};
 if(bank.size()!=19||bank.begin()->first!=92||bank.rbegin()->first!=110)throw runtime_error("missing rows");
 for(auto &[t,A]:bank){j=t;best=0;seen=0;fill(ok.begin(),ok.end(),0);fill(high.begin(),high.end(),0);
 for(const string&w:A){seed=w;if((int)w.size()!=j+1||val(w)!=7)throw runtime_error("bank");
  have.assign(P.size(),0);U a;int s=0;if(!add(0,a))throw runtime_error("zero");
  for(char g:w){s+=g-'0';if(!add(s,a))throw runtime_error("anchor residues");}
  string rev=w;reverse(rev.begin(),rev.end());bits="1";pre.clear();post.clear();left(0,edge(rev),s,edge(w));}
 const auto &x=expected[j-92];if(j!=x[0]||A.size()!=x[1]||seen!=x[2]||best!=x[3])throw runtime_error("census");
 cout<<j<<" "<<A.size()<<" "<<seen<<" "<<best<<" "<<example[best]<<endl;
 for(int i=110;i<N;i++)if(ok[i])cout<<" depth "<<i<<" "<<ok[i]<<" "<<high[i]<<endl;
 }
}

```

Direct witness and small-prime controls:

```js
const P=[];for(let p=2;p<=5000;p++)if(P.every(q=>p%q))P.push(p);
const marks=[["373578765735769219998757875127956375675343576959615949576953615367956391635769956997657327998997875343578997897569975",101],["912151833723378739237927335646879987534357879989972375697969596753637963576359697569316351695967534357657365972157875789991",92]];
for(const [w,j] of marks){
 let s=[0],a=[...w].map(Number),shift=false;
 for(const g of a)s.push(s.at(-1)+g);
 if(P.some(p=>p>2&&p<=s.length&&new Set(s.map(x=>x%p)).size===p))throw Error("admissibility");
 for(let t=0,L=a.length;L>0;L--,t++){
  if(t===j){const r=a.slice(0,L);shift=r.includes(7)&&r.every(x=>x===1||x===7);}
  if(L===1&&(!shift||a[0]!==6))throw Error("literal witness");
  for(let i=0;i<L-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
 }
}
let n=0,h=0,maxRun=0;
for(let i=1;P[i]<=181;i++){
 let j=i;while(j+1<P.length&&P[j+1]-P[j]<=18)j++;
 if(j+1>=P.length)throw Error("short prime table");
 maxRun=Math.max(maxRun,j-i);
 const a=P.slice(i+1,j+1).map((q,k)=>(q-P[i+k])/2);
 for(let t=0,L=a.length;L>0;L--,t++){
  if(t>=111){n++;h=Math.max(h,a[0]);}
  for(let k=0;k<L-1;k++)a[k]=Math.abs(a[k]-a[k+1]);
 }
}
if(n!==861||h!==1||maxRun!==152)throw Error("small-prime check");
```
