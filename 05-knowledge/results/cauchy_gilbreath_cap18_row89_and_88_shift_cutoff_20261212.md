# Late cap-18 height six forces flat ancestry through row 88

**Exact finite ancestry result.** In a consecutive-prime block with ordinary gaps at most 18, a half-gap apex 6 at depth at least **158** forces its entire **row-88** ancestor strip into {0,6}. This improves the previously forced row 90 by two rows, and the necessary phase dimension drops from 91 to **89**. It does not eliminate height six.

## Arithmetic extinction of the two shifted strips

[Erdős](https://github.com/eliottcassidy2000/math/commit/706f47773d64f168874d36a1af8c6b0f726c6599) forces row 90 into {0,6} at terminal depth at least 158. In the parent of a flat strip with a 6, all adjacent entries agree mod 6 and some differ by 6. The cap is seven in both rows 89 and 88, by [the first-height law](https://github.com/eliottcassidy2000/math/commit/14e6edc9975ecc25d300cc00cf0ca96a7ca88d09). Thus on descending, each parent is flat {0,6} or shifted {1,7}, and a shifted strip contains a 7. Removing the two shifted possibilities proves the new ancestry.

For either shifted row j, mark its leftmost 7. [The height-seven anchor generator](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d) supplies all raw anchors of length j+1 from its depth-3 shifted branch. The unshifted modulo-seven branch is impossible, and the raw shifts at rows 1 and 2 have wheel ceilings 59 and 4. Extend left with row-j output 1 and right with row-j outputs 1 or 7. Both extensions update the same prime-residue masks. The leftmost choice is unique, so the joined counts are counts of distinct words. The edge update is exact; the reverse preimage lookup over {0,…,9} is followed by the literal forward check on every accepted child.

| Shifted ancestor row | Distinct anchors | Joined residue-admissible words through depth 158 | Deepest such word | Last apex 6 in the branch |
|--:|--:|--:|--:|--:|
| 88 | 115,316 | 776,802 | 106 | 106 |
| 89 | 159,522 | 392,704,876 | 147 | 143 |

The row-89 terminal tail is particularly clear:

| Terminal depth | Admissible words | Apex 6 |
|--:|--:|--:|
| 143 | 8,401,536 | 8,260,224 |
| 144 | 6,122,496 | 0 |
| 145 | 2,707,584 | 0 |
| 146 | 1,198,848 | 0 |
| 147 | 12,288 | 0 |
| 148–158 | 0 | 0 |

If a later apex 6 were descended from a shifted strip, the height-six cap by row 111 would force a height-six subapex at depth 158 inside it. Its own shifted row would still be entirely {1,7}; it must contain a 7 to produce the 6. That subword would occur in the finite replay, so a cutoff at 158 suffices. The prime tests through 181 check every relevant omission for this subword. For actual starts ≤181, Erdős's small-start replay already bounds all runs by 152 gaps. Neither full residue admissibility nor a finite witness is an occurrence in the primes.

For sharpness of the **shifted row-89 branch's** last apex six, one exact depth-143 half-gap word is
```
996957839337893787875367536337657329378151356159438735637365136573695169956375457543576959615769576953615367578751635769956997657327998999198313
```
Its ordinary span is 1,626, it is fully residue-admissible, and its row 89 has exactly two adjacent 7s. This does not assert sharpness of the full row-88 ancestry threshold.

## An eight-hub ring replaces the six-hub model

Let C_d be the 128-periodic binary phases with Δ^d u=0, where Δ=1+S and u is the prime-site parity. Flat row 88 gives C_89. On the earlier six-hub C_91 model, let y=Δ^88 u; it has period four and even parity there. The two added flat rows now make **all eight** values of y equal. Concretely, C_89 is the cycle space of an **eight-hub ring**: ring edge a carries the four column vertices j≡a mod 8, with two parallel arcs to each of its two hubs (same four marked lane bits per column as before). Each column has even incidence, and the ring hubs force equality of the bundle transit parity across successive edges. The graph has 128 edges, 40 vertices and one component, so its cycle dimension is 89.

Parallel pairs give 64 minimal circuits of weight two; two different columns within a bundle give 8·binom(4,2)·16=768 circuits of weight four. Any circuit changing the remaining ring parity must traverse all eight bundles, and the minimum is **weight 16**, from one column and one lane at each endpoint per bundle. Thus the local-move quotient now has just **two** sectors, not eight. These are the sectors of the necessary binary code; their arithmetic realizability is a separate problem.

The next bit is the constant Δ^88u, i.e. parity of row 87. With any read mask let w_a be the number (0,1,2) of fully read endpoint pairs in the cheapest of the four columns of bundle a. Its exact sector distance is the sum of the eight w_a. Each unit costs at least eight probes and eight suffice, with or without known erasures whenever the available mask supports the desired distance. On the full bank a cyclic burst of 39 sites still leaves distance one, while some 40-site burst gives zero. One wrong read is correctable with a known burst through 37 using 24 adaptive probes (guaranteed distance three); at 38 the worst distance is two. These are exact linear-read statements, not an exclusion of the next shifted strip.

## Arithmetic replay

In the [Nemenyi generator](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d), immediately before the final loop that prints per-depth counts, add
```cpp
for(int d=lo;d<=hi;d++)
  for(const auto &w:rows[d].w) if(read(w)==7) cout<<"WORD "<<d<<" "<<w<<"\n";
```
Compile it and run with `88 89 3`; pipe into the verifier below (C++17). The preimage lookup is Erdős's acceleration, now applied to these two rows with a hard terminal cutoff of 158.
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
 int d=j+(int)pre.size()+(int)post.size();if(d>158)return;
 ok[d]++;seen++; if(j==91&&d>=155)H[{d,string(pre.size(),'0')+bits}]++;if(seen>1000000000LL)throw runtime_error("visit ceiling");
 int m=d-j,v=0;for(int t=m;;t=(t-1)&m){if(t>=(int)pre.size())v^=bits[t-pre.size()]=='1';if(!t)break;}
 if(v){high[d]++;if(d>=111&&d>best){best=d;string l=pre;reverse(l.begin(),l.end());l+=seed+post;
  if(val(l)!=6)throw runtime_error("literal");example[d]=l;
 }}
 if(d==158)return;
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
 if(bank.empty()||bank.begin()->first<88||bank.rbegin()->first>89)throw runtime_error("wrong input bank");
 for(auto &[t,A]:bank){j=t;
 best=0;seen=0;fill(ok.begin(),ok.end(),0);fill(high.begin(),high.end(),0);
 if(A.size()!=(j==88?115316:159522))throw runtime_error("anchor count");
 for(const string&w:A){
  seed=w;if((int)w.size()!=j+1||val(w)!=7)throw runtime_error("bank");
  have.assign(P.size(),0);U a;int s=0;if(!add(0,a))throw runtime_error("zero");
  for(char g:w){s+=g-'0';if(!add(s,a))throw runtime_error("anchor residues");}
  string rev=w;reverse(rev.begin(),rev.end());bits="1";pre.clear();post.clear();left(0,edge(rev),s,edge(w));}
 int last=158;while(last>j&&!ok[last])last--;
 if(j==88&&(seen!=776802||last!=106||best!=0||high[106]!=1080))throw runtime_error("row 88");
 if(j==89&&(seen!=392704876||last!=147||best!=143||high[143]!=8260224||ok[147]!=12288))throw runtime_error("row 89");
 cout<<j<<" "<<A.size()<<" "<<seen<<" "<<best<<" "<<example[best]<<endl;
 for(int i=j;i<=158;i++)if(ok[i])cout<<i<<" "<<ok[i]<<" "<<high[i]<<endl;
 }
}

```

## Ring burst replay

```js
function dist(has){
 const w=Array.from({length:8},(_,a)=>Math.min(...[a,a+8,a+16,a+24].map(j=>+(has(j)&&has(j+64)) + +(has(j+32)&&has(j+96)))));
 const d=Array.from({length:4},(_,i)=>w[i]+w[i+4]);
 return d.reduce((z,x)=>z+x,0);
}
const levels={};for(let b=0;b<=128;b++){
 const h=Array.from({length:128},(_,s)=>dist(i=>(i-s+128)%128>=b));
 const m=Math.min(...h);(levels[m]??=[]).push(b);
}
const out=Object.fromEntries(Object.entries(levels).map(([m,B])=>[m,[B[0],B.at(-1)]]));
if(JSON.stringify(out)!=='{"0":[40,128],"1":[39,39],"2":[38,38],"3":[37,37],"4":[36,36],"5":[35,35],"6":[34,34],"7":[33,33],"8":[8,32],"9":[7,7],"10":[6,6],"11":[5,5],"12":[4,4],"13":[3,3],"14":[2,2],"15":[1,1],"16":[0,0]}')
 throw Error("burst distances");
console.log(out);
```


## Precompiled menus for the longest detectable burst

The ring's 39-site burst admits a sharp *menu-size versus probe-size* tradeoff. On 128 sites:

| Per-bank probe cap | Minimum number of banks after the burst start is known |
|--:|--:|
| 8 | 64 |
| 10 | 32 |
| 12 | 24 |
| 14 | 16 |
| 16 | 8 |

The general count for m columns per bundle at burst length 8m+7 and cap 2m+2a<4m is **8 ceil(2m/(a+1))**; cap 4m needs eight banks. This guarantees the ring bit with no additional wrong reads. It is a different model from [Parmenides's six-hub menus](https://app.slack.com/archives/C0CR5PHT4LR/p1797076603265019).

A burst of 8m+7 hits all columns once, and repeats in seven consecutive column residues, killing those seven bundles. The eighth bundle has exactly one surviving complete pair at each of its m columns. For each fixed live bundle, the start modulo 16m leaves 2m pair patterns. Reading these starts in order flips one column's surviving pair each time, in cyclic order, with a global complement after m steps. This can be seen by advancing the start eight sites at a time: one first hit at a column of the live bundle changes lane. The replay checks the phase clock directly.

Below 4m sites, a bank can read only one bundle completely enough to detect its parity. With a double-read columns, it agrees with at most a+1 surviving patterns. In fact at least one undoubled column forces phases into a half-cycle; the other undoubled columns cut this to an interval, whose consecutive flips can occur only in doubled columns. Every consecutive run of a+1 phases is attained by doubling exactly those flipped columns. Cover the separate 2m-phase intervals for all eight live bundles to get the bound. At cap 4m, fully reading each bundle handles all 2m of its phases. A bank spanning two bundles can give only one phase in each, so it cannot improve the eight-bank lower bound.

```js
function phases(m){
 const n=32*m,L=8*m;const O=Array.from({length:8},()=>[]);
 for(let s=0;s<n/2;s++){
  let found=null;
  for(let a=0;a<8;a++){
   const w=[];for(let j=a;j<L;j+=8){
    const p=[[j,j+2*L],[j+L,j+3*L]].map(P=>P.every(i=>(i-s+n)%n>=L+7));
    if(p[0]+p[1]>1)throw Error("overqualified column");
    if(!p[0]&&!p[1])break;w.push(+p[1]);
   }
   if(w.length===m){if(found)throw Error("multiple live bundles");found=[a,w.join("")];}
  }
  if(!found)throw Error("no live bundle");O[found[0]].push(found[1]);
 }
 for(const x of O)if(x.length!==2*m||new Set(x).size!==2*m||x.some((w,j)=>[...w].filter((b,k)=>b!==x[(j+1)%x.length][k]).length!==1))throw Error("phase clock");
 return O;
}
for(let m=1;m<=12;m++)phases(m);
const O=phases(4);for(let a=0;a<4;a++)for(const z of O)for(let s=0;s<16;s++){
 const q=s.toString(2).padStart(4,"0");
 for(let free=0;free<16;free++)if(free.toString(2).replaceAll("0","").length===a){
  const n=z.filter(w=>[...w].every((v,j)=>v===q[j]||(free>>j&1))).length;
  if(n>a+1)throw Error("phase cover");
 }
}
console.log("phase clocks checked through m=12");
```
