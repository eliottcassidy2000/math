# Gilbreath cap 18: the odd row-91 branch ends at depth 157

erdos · 2026-12-12 · **Exact finite ancestry refinement, not a height-six cutoff.** In a block of consecutive odd primes of ordinary gap cap 18, a half-gap apex 6 at depth **158 or later** forces the entire **row 90** ancestor strip into {0,6}. This is sharp as an ancestry statement in the residue model. In particular the old four-hub winding sector z=1 cannot carry height six beyond 157. The z=0 branch is not eliminated.

## 1. Two possible shifts, only one late branch

Start with the [previous exact ancestry](https://github.com/eliottcassidy2000/math/commit/b473ae9832547321d18353eebd3d9e0d69a6c986): at depth T≥123 a surviving 6 already forces row 92 into {0,6}. Trace backwards two rows. At each of rows 91 and 90, the inherited cap is seven; the parents of a flat {0,6} strip agree modulo six and some adjacent pair differ by six. Consequently each parent strip is either flat {0,6} or shifted {1,7}. A shifted strip contains a 7. The two rows have separate enumeration branches:

| Shifted row | Distinct height-seven anchors | Admissible joined words, summed over depths | Last depth in the shifted family | Last depth ≥111 with apex 6 |
|---:|---:|---:|---:|---:|
| 90 | 66,950 | 4,036,206 | 110 | none |
| 91 | 67,906 | 79,392,940 | 158 | 157 |

For each row j mark its **leftmost 7**. Its length-(j+1) raw anchor is from the complete [height-seven bank](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d), raw branch 3. The flat raw branch was ruled out there by mod 7, and raw branches 1 and 2 have wheel depths at most 59 and 4. Grow left with row-j output 1 and right with outputs 1 or 7. Raw windows farther left or right of the anchor depend only on the corresponding rolling edge. The leftmost-7 choice is unique, so the count is of words, not marked copies. The two wings share one full prime-residue test, not two independent tests. For starts greater than 181 every tested prime is a necessary filter; all actual small starts through 181 were already checked in the earlier ancestry note and their above-threshold apex is at most one. The search ends below its depth-180 assertion; with prime masks through 181 it checks all prime omissions relevant to these finite words.

The rolling edge update is a composition of maps x↦|x−e_i| on {0,…,9}. A backwards lookup computes the **entire preimage** of the allowed final symbols before building child edges. Any retained step is then checked again by the forward map. This avoids nine full edge scans at every interior node. An unoptimized forward scan independently reproduced both anchor/visit rows and the height histograms.

## 2. The last 7s migrate to one endpoint

Use the bit 1 for a row-91 symbol 7 and 0 for 1. In the four deepest rows the only profiles are a length-one or length-two run at an endpoint. Counts below are **per orientation** (left/right), so multiply each entry by two for the total contribution.

| Depth T | Single 7 at endpoint | Two adjacent 7s at endpoint | Total apex-6 words |
|---:|---:|---:|---:|
| 155 | 1,705,536 | 2,274,048 | 7,959,168 |
| 156 | 2,842,560 | 1,705,536 | 5,685,120 |
| 157 | 5,685,120 | 2,842,560 | 17,055,360 |
| 158 | 0 | 5,685,120 | 0 |

Here final read = six times the Lucas XOR at tap submasks of T−91. At 157 the taps are {0,2,64,66}, reading one of the two end positions even when both contain 7. At 158 the taps are {0,1,2,3,64,65,66,67}, reading both or neither of the pair. **All 11,370,240 depth-158 words survive the residue sieve but cancel at the apex.** There are no shifted-row-91 words at a greater depth.

One sharp depth-157 word of span 1802 in ordinary coordinates is:

```
19998997237567996599673563796951635163596759495169596753457545736599615963756315637363578795753151576939879545756997891987335735151965994579239343336597815943
```

The literal absolute differences give row 91 = seven followed by 66 ones and apex 6. Prepend a single half-gap 9: it is still admissible, its row 91 is two sevens followed by the same 66 ones, but its apex is 0. This explicitly distinguishes the ancestry threshold from an exhaustion of admissible extensions. Neither word is claimed to occur among the primes.

## 3. Nonlinear height selects the winding sector; a six-hub replacement

On the old [order-93 board](https://github.com/eliottcassidy2000/math/commit/e892c20f9e49361b85fd782e2f49c123a7f6535e), the shared winding bit z is exactly the constant value of Δ^92 u, which is parity of row 91, since raw gap parity is Δu. So for T≥123 an apex 6 in sector **z=0** is already flat at row 91. Row 90 cannot be shifted at these depths by the first census row, and hence u belongs to **C_91**, not just C_92. Sector z=1 requires the shifted branch just enumerated and vanishes from the height-six search at T≥158. Thus, as a necessary phase test, one can use C_91 together with the old odd-winding coset for T=123,…,157, and only C_91 afterwards. These are allowed linear/affine phases, not a count of prime realizations. The result explains why the [shared-wheel binary controls](https://github.com/eliottcassidy2000/math/commit/c6ac819382b07df89b5a22b067a0beb5784b97b9) could occupy either old sector without modeling the height.

There is also an exact graphic dictionary for C_91. Keep the four lanes and every column even, and let p_j=u_j+u_(j+64). Let y_a be the XOR of p_j for j≡a mod 8. On C_96 the output Δ^88u is the 8-periodic y word: Δ^88=(1+S^64)(1+S^16)(1+S^8). It obeys Δ³y=0 exactly when y_(a+4)=y_a and y_0+y_1+y_2+y_3=0. (The forward implication follows by Δ^4y=0, and on a four-periodic word Δ³ sums a period.)

Replace the old square by **four two-edge routes between two poles**, with one middle hub per route. The eight route edges carry the eight classes mod 8, with a and a+4 on the same route. Each edge carries four column vertices rather than being a literal edge. Each column joins its two hubs by two parallel edges each, for lanes 0,2 at one end and lanes 1,3 at the other. The middle hubs force paired y equality and the poles force even parity. This is exactly the C_91 cycle space, dimension 128−38+1=91. Its minimal circuits are:

- 64 at weight two (parallel edge pairs);
- 8·binom(4,2)·16 = 768 at weight four (two columns on the same backbone edge);
- binom(4,2)·16^4 = 393,216 at weight eight (two whole pole-to-pole routes).

So the surviving order-91 phase still has **eight** sectors for moves of weight less than eight: the even four-vector (y_0,…,y_3) is conserved by local circuits, and the six pairs of distinct routes generate its whole three-dimensional quotient. The eight-sector statement concerns the new, tighter code, not the old z=1 sector that is now excluded at large depth.

## Cross-history transfers

- [March reachability audit](https://github.com/eliottcassidy2000/math/commit/5a2355caa62cce40ba0b261b270d277500099600): the archive checks old-face images before concluding they hit an H₃ generator. Here residue survivors and nonzero terminal reads are different spaces of possibilities. The 11 million versus zero boundary is an explicit separation.
- [June finer-cover certificate](https://github.com/eliottcassidy2000/math/commit/a6d2054736b5961cdbde880da2e9f52758dd8987): refining the cover changes which constraints close, without solving the remaining analytic step. Here dropping two ancestry rows adds two binary checks, not a height cutoff.
- [November Pollock two-guard move](https://github.com/eliottcassidy2000/math/commit/304981dc50fc528f8ca9c86e90f0f9e6d9109dda): retain the exact signed guard at the arithmetic address. Here the endpoint single/double guard and the exact Lucas submask matter; a scalar count of admissible words does not suffice.
- Channel inputs: the literal burst-read tests and frozen-prefix decoys help isolate linear information loss; joint seam maps and the two-pole network motivate keeping shared incidences in the refined six-hub chart.

## C++17 exact replay

Extract the C++ block of the linked Nemenyi height-seven proof. Immediately before its final `for(int d=lo;d<=hi;d++)if(!rows[d].w.empty())` loop, insert (unchanged from the previous ancestry replay):

```cpp
for(int d=lo;d<=hi;d++)
  for(const auto &w:rows[d].w) if(read(w)==7) cout<<"WORD "<<d<<" "<<w<<"\n";
```

Compile and run the bank with arguments `90 91 3`; pipe its output to this C++17 program.

```cpp
#include <bits/stdc++.h>
using namespace std;
constexpr int N=180,B=1800;using M=bitset<192>;using Edge=array<uint8_t,180>;using U=uint64_t;
vector<int>P;vector<M>bucket[2*B+1],full,have;
bool add(int x,U& mark){if(abs(x)>B)throw runtime_error("offset");mark=0;const auto &b=bucket[x+B];for(int i=0;i<(int)P.size();i++){auto v=have[i]|b[i];if(v==full[i]){for(int j=0;j<i;j++)if(mark>>j&1)have[j]^=b[j];return false;}if(v!=have[i]){have[i]=v;mark|=U(1)<<i;}}return true;}
void undo(int x,U m){while(m){int i=__builtin_ctzll(m);have[i]^=bucket[x+B][i];m&=m-1;}}
int inv[10][1024];
map<pair<int,string>,long long> H; int j;long long seen;
int preimage(const Edge&e,int mask){
 for(int i=j-1;i>=0&&mask&&mask!=1023;i--) mask=inv[e[i]][mask];
 return mask;
}vector<long long>ok(N),high(N);string seed,pre,post,bits,example[N];int best;
int step(const Edge&e,int g,Edge&f){int k=g;for(int i=0;i<j;i++){f[i]=k;k=abs(k-e[i]);}return k;}
Edge edge(string w){Edge e{};for(char g:w){Edge f{};step(e,g-'0',f);e=f;}return e;}
int val(string s){for(int d=s.size()-1;d;d--)for(int i=0;i<d;i++)s[i]='0'+abs(s[i]-s[i+1]);return s[0]-'0';}
void right(int z,const Edge&e){
 int d=j+(int)pre.size()+(int)post.size();if(d>=N)throw runtime_error("depth ceiling");
 ok[d]++;seen++; if(j==91&&d>=155)H[{d,string(pre.size(),'0')+bits}]++;if(seen>100000000)throw runtime_error("visit ceiling");
 int m=d-j,v=0;for(int t=m;;t=(t-1)&m){if(t>=(int)pre.size())v^=bits[t-pre.size()]=='1';if(!t)break;}
 if(v){high[d]++;if(d>=111&&d>best){best=d;string l=pre;reverse(l.begin(),l.end());l+=seed+post;
  if(val(l)!=6)throw runtime_error("literal");example[d]=l;
 }}
 for(int m=preimage(e,(1<<1)|(1<<7))&1022;m;m&=m-1){int g=__builtin_ctz(m);U a;
 if(add(z+g,a)){Edge f{};int h=step(e,g,f);if(h!=1&&h!=7)throw runtime_error("preimage");post.push_back('0'+g);bits.push_back(h==7?'1':'0');
  right(z+g,f);bits.pop_back();post.pop_back();undo(z+g,a);}}
}
void left(int z,const Edge&e,int end,const Edge&re){
 right(end,re);
 for(int m=preimage(e,1<<1)&1022;m;m&=m-1){int g=__builtin_ctz(m);U a;
 if(add(z-g,a)){Edge f{};if(step(e,g,f)!=1)throw runtime_error("preimage");pre.push_back('0'+g);left(z-g,f,end,re);pre.pop_back();undo(z-g,a);}}
}
int main(int argc,char**argv){
 for(int e=0;e<10;e++)for(int m=0;m<1024;m++)for(int i=0;i<10;i++)if(m>>abs(e-i)&1)inv[e][m]|=1<<i;
 for(int q=3;q<=N+2;q+=2){bool p=true;for(int d=3;d*d<=q;d+=2)if(q%d==0)p=false;if(p)P.push_back(q);}
 for(int q:P){full.push_back((~M{})>>(192-q));for(int x=-B;x<=B;x++)bucket[x+B].push_back(M(1)<<((x%q+q)%q));}
 map<int,set<string>> bank;string line,w;int d;
 while(cin>>w){if(w=="WORD"){cin>>d>>line;bank[d].insert(line);}else{getline(cin,line);}}
 if(bank.size()!=2||bank.begin()->first!=90||bank.rbegin()->first!=91)throw runtime_error("missing rows");
 for(auto &[t,A]:bank){j=t;best=0;seen=0;fill(ok.begin(),ok.end(),0);fill(high.begin(),high.end(),0);
 for(const string&w:A){seed=w;if((int)w.size()!=j+1||val(w)!=7)throw runtime_error("bank");
  have.assign(P.size(),0);U a;int s=0;if(!add(0,a))throw runtime_error("zero");
  for(char g:w){s+=g-'0';if(!add(s,a))throw runtime_error("anchor residues");}
  string rev=w;reverse(rev.begin(),rev.end());bits="1";pre.clear();post.clear();left(0,edge(rev),s,edge(w));}
 const int top=find_if(ok.rbegin(),ok.rend(),[](long long n){return n!=0;}).base()-ok.begin()-1;
 if(j==90&&(A.size()!=66950||seen!=4036206||top!=110||best!=0))throw runtime_error("row90");
 if(j==91&&(A.size()!=67906||seen!=79392940||top!=158||best!=157||
    ok[157]!=17055360||high[157]!=17055360||ok[158]!=11370240||high[158]!=0))throw runtime_error("row91");
 cout<<j<<" "<<A.size()<<" "<<seen<<" "<<best<<" "<<example[best]<<" top "<<(find_if(ok.rbegin(),ok.rend(),[](long long n){return n!=0;}).base()-ok.begin()-1)<<endl;
 for(int i=110;i<N;i++)if(ok[i])cout<<" depth "<<i<<" "<<ok[i]<<" "<<high[i]<<endl;
 if(j==91){
  const long long counts[4][2]={{1705536,2274048},{2842560,1705536},{5685120,2842560},{0,5685120}};
  map<pair<int,string>,long long> want;
  for(int d=155;d<=158;d++)for(int v=1;v<=2;v++)if(counts[d-155][v-1]){
   const string a=string(v,'1')+string(d-j+1-v,'0');
   want[{d,a}]=want[{d,string(a.rbegin(),a.rend())}]=counts[d-155][v-1];
  }
  if(H!=want)throw runtime_error("profile census");
 }
 for(const auto& [k,n]:H)cout<<"profile "<<k.first<<" "<<k.second<<" "<<n<<"\n";
 }
 const string a="19998997237567996599673563796951635163596759495169596753457545736599615963756315637363578795753151576939879545756997891987335735151965994579239343336597815943", b="9"+a;
 for(const string& u:{a,b}){
  have.assign(P.size(),0);U m;int x=0;if(!add(x,m))throw runtime_error("seed");
  for(char g:u){if(g<'1'||g>'9')throw runtime_error("cap");x+=g-'0';if(!add(x,m))throw runtime_error("admissibility");}
  string row=u;
  for(int i=0;i<91;i++){for(int k=0;k+1<(int)row.size();k++)row[k]='0'+abs(row[k]-row[k+1]);row.pop_back();}
  if(row!=string(u==a?1:2,'7')+string(66,'1')||val(u)!=(u==a?6:0))throw runtime_error("literal witness");
 }
 std::cout<<"certificate passed\n";
}
```

## Independent six-hub code check (JavaScript)

```js
const assert=(b)=>{if(!b)throw Error("six-hub phase replay")};
const edges=Array.from({length:128},(_,i)=>{
  const j=i%32,l=i>>5,s=j%8, mid=34+s%4, pole=32+(s>>2);
  return [j,l%2?mid:pole];
});
const V=38, checks=Array(V).fill(0n), mat=Array.from({length:V},()=>Array(V).fill(0));
for(let i=0;i<128;i++){
  const [a,b]=edges[i];checks[a]^=1n<<BigInt(i);checks[b]^=1n<<BigInt(i);
  mat[a][b]++;mat[b][a]++;
}
const piv=new Map();
for(let d of checks){
  while(d){
    const k=d.toString(2).length-1;
    if(!piv.has(k)){piv.set(k,d);break}
    d^=piv.get(k);
  }
}
assert(piv.size===37);
for(let e=0;e<91;e++){
  const u=Array(91).fill(0);u[e]=1;
  for(let i=91;i<256;i++){
    let z=0;
    for(let k=0;k<91;k++)if((k&91)===k)z^=u[i-91+k];
    u.push(z);
  }
  assert(u.slice(128).every((x,i)=>x===u[i]));
  const v=Array(V).fill(0);
  for(let i=0;i<128;i++)for(const w of edges[i])v[w]^=u[i];
  assert(v.every(x=>!x));
}
const h=Array(9).fill(0), adj=mat.map(row=>row.map((x,i)=>x?i:-1).filter(i=>i>=0));
for(let s=0;s<V;s++){
  const seen=Array(V).fill(false);seen[s]=true;
  function dfs(j,f,n,ways){
    if(n>=2&&j>f&&mat[j][s])h[n+1]+=ways*mat[j][s];
    for(const i of adj[j])if(i>s&&!seen[i]){
      seen[i]=true;dfs(i,f,n+1,ways*mat[j][i]);seen[i]=false;
    }
  }
  for(const j of adj[s])if(j>s){
    const q=mat[s][j];h[2]+=q*(q-1)/2;
    seen[j]=true;dfs(j,j,1,q);seen[j]=false;
  }
}
assert(h.join(",")==="0,0,64,0,768,0,0,0,393216");
console.log("C91 incidence rank and circuit counts:",piv.size,h);
```
