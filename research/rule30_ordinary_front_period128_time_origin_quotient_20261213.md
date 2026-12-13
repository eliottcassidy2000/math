# Ordinary Rule 30: 1,118,828 period-128 finite front cycles, none infinite

**Exact result.** For ordinary Rule 30 in the right-moving frame with zero exterior and leading bit 1, the anchored width-n strip has 143,381,760 words fixed by 128 ticks once n≥2035. At those widths there are exactly 1,118,828 cycles of *least* period 128. Nevertheless no such cycle extends to an infinite front at period 128: the only infinite front with period dividing 128 is the known alternating tail, of least period 2 (two time phases).

This extends the [period-64 census and sink test](https://github.com/eliottcassidy2000/math/commit/34eeb66549cfdb8d5f9c30a7d55d0138f66bd7c1) for **ordinary** Rule 30, not the complement-reset Fibonacci count. The frame is the reflected one-sided convention of [Rowland's primary paper](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf). The result classifies bounded time histories on moving fronts, not center-column behavior or larger temporal periods.

## Delete the arbitrary time origin, not the history

Put x'_j=x_j XOR (x_(j−1) OR x_(j−2)), x_(−1)=x_(−2)=0. A t-periodic time-history pair (a,b) has possible next history c satisfying Δc=a OR b for the *cyclic temporal difference* Δ. If a OR b has odd weight there is no c; otherwise there are the two complementary choices. Starting at (0,1^t) and reading time zero is a bijection between concrete spatial walks and anchored width-n words whose period divides t.

Simultaneous cyclic rotation of the two histories is a graph automorphism: the nonlinear OR commutes with rotation, as does Δ. Canonicalize the pair under this one common rotation, yes; canonicalizing the two histories separately would discard their relative phase and can change OR. Keep *two parallel edges* when complementary continuations land in the same orbit of histories. Each representative has the same outgoing multiset of projected edges as any other representative. Thus walk counts lift with multiplicity, and an infinite quotient walk lifts step by step by choosing the matching representative; it is not necessary to close its time-origin rotation after one spatial loop. Finite sink peeling on the quotient gives exactly the classes with infinite right extension.

| Temporal divisor | Concrete reachable pairs | Pairs up to common time rotation | Live classes | Longest continuation after a marked first collision |
|---:|---:|---:|---:|---:|
| 64 | 171,779 | 2,725 | 3 | 103 more columns |
| 128 | 143,381,763 | 1,121,553 | 3 | 2,032 more columns |

The three live classes are the root, (all-ones,A), and (A,complement A), where A alternates in time. Their concrete orbit sizes are 1,2,2 respectively. The only live projected transitions are a double root edge to the second class, one continuation to the third class, and a self-loop there (it exchanges phases before the quotient). No hidden live class survives.

## Read the total from the first collision

After the arbitrary phase choice for x_1, an all-alternating continuation has exactly one safe choice at each site. Its other choice deliberately repeats the preceding history and enters the single dead class (A,A) up to time rotation. This is true from the step that appends x_2 onward: (all-ones,A) drives a constant 1, and so does (complement A,A). Therefore for width n≥2 the anchored count is
```text
F_t(n) = 2[1 + sum_{k=0}^{n-3} w_t(k)],
```
where w_t(k) counts length-k walks from the first-collision class and an empty sum is zero. Count all its walks by reverse dynamic programming on the sink-peeled DAG: W(v)=1+Σ W(child), with edges counted at multiplicity. The recurrence counts words stopping at any of the allowed lengths. For t=128 the collision class has W=71,690,879 and longest continuation 2032. Hence the census first stabilizes at width 2035. The divisor-64 count is 171,776 at these widths, giving (143,381,760−171,776)/128=1,118,828 cycles of least period 128. These are anchored counts; left-padding copies with different rightmost-1 positions would be an additional operation.

**A maximally long finite witness with first collision at column 2** (read rightmost bit first):
```text
1111101110000110111110101101010011001101100001001111101000100101001101001000110010010000011001101010001101010001101010000010100000100100000111100010001000001111010011000101111110110110001101000111000000111101010101100111111111101001000111100000100000111111001111101001101111010010011001000111101000001010000000000011001011000000101101011101010001010100101101101100011011010001100110010100100101001010111000101100001011111110001101000100001010101011100101001100000111011110100000111010100000111100001110101111100011111000101110010100101100111010010011000100000000101100001001110111111100011101011100000110000001111100100000100110010111110111001011100000101110110111110000101101100100000100010011000010010010010010011010100011010001000000101101011010001001010101110100111101101001111010100011111010000010011001100110111101001000011000001101011111101000011101010011001100101111000010100010100100001111010000010011100100010111011101010100011000001010101100000001101100000111110101000010001110001000011101000000111011110101101000111000001101000100110000101100111111001000010100100010010010000000011011011110100010111010000110100110010010111111101111010100110110011110110111011001011000110011110010011100110001100101011101100011101101001100100101011000000101111011111101010101010111110001001110000000111011100011101111001101101000101000101010000010011110110010001001010111001010100000100110011111000000110100101100010100011010000110111100011001100101101001100111111101110110011011101111001110001101011011001001001110011100101101010111111101101010010101100011000000000011100101000111111000011100101010110001111000100001010101110101111010011111111010111111111000011010110010001001101001000110000100111110110010111000101011001000100111110101011110000100011001101101010111110100101110000010110111110101110110010011110000100111000011110000100010010111010111010110101100011001110110000111011100000100010011010011000101000011010000011001111110100001011001101111110001110101010001011110100001010000101011111111111110001010011000100001101000100011111
```
The replay constructs it using dead-graph height labels and independently iterates the ordinary rule on that word until its first return to certify exact period 128. The witness cannot append a bit without leaving the divisor-128 class at this fixed marked prefix. This is not a longest possible width of a finite period-128 tape, since moving the first collision later gives arbitrarily long finite tapes.

## Reproduce

Save the source below as `front.cpp`. Compile with `g++ -O3 -std=c++17 front.cpp -o front`; run `./front 64` and `./front 128`. The 128 run completes the reachable closure, even though the exploratory cap of 500,000 phase classes did not. The bit word is stored in reversed time order so the prefix XOR inverts the cyclic difference when its parity is even. All comparisons are exact. The dictionary compares the entire pair and uses a hash only to select a probe start. Orbit sizes are verified by cyclic shifts; the bit-to-bit witness replay is independent of the quotient transitions.

```cpp
#include<bits/stdc++.h>
using namespace std; using U=unsigned __int128; using V=uint64_t;
struct P { U a,b; bool operator==(const P&x) const{return a==x.a&&b==x.b;} };
V mie(V x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
struct Hash {size_t operator()(P p)const{return mie((V)p.a+0xe7037ed1a0b428dbULL*(V)(p.b>>64))^mie((V)p.b+0x8ebc6af09c88c6e3ULL*(V)(p.a>>64));}};
int T;U MASK;U rot(U a,int i){if(!i||i==T)return a;return ((a>>i)|(a<<(T-i)))&MASK;}
P canon(P x){
 int i=0,j=1,k=0,t=T-1;
 while(i<T&&j<T&&k<T){
  int p=(i+k)&t,q=(j+k)&t;int z=((x.a>>p)&1)*2+((x.b>>p)&1),w=((x.a>>q)&1)*2+((x.b>>q)&1);
  if(z==w){k++;continue;}
  if(z>w){i+=k+1;if(i<=j)i=j+1;}
  else{j+=k+1;if(j<=i)j=i+1;}k=0;
 }
 auto r=min(i,j);return {rot(x.a,r),rot(x.b,r)};
}
int orbit(P p){int i=1;for(;i<T;i*=2){if(rot(p.a,i)==p.a&&rot(p.b,i)==p.b)return i;}return i;}
struct Flat{
 vector<uint32_t> table; vector<P> &s; size_t mask;
 Flat(vector<P>&v):table(1<<14),s(v),mask(table.size()-1){}
 void rehash(){vector<uint32_t> next(table.size()*2);mask=next.size()-1;
  for(uint32_t j=0;j<s.size();j++){size_t i=Hash{}(s[j])&mask;while(next[i])i=(i+1)&mask;next[i]=j+1;}table.swap(next);}
 uint32_t add(P p){if(s.size()*10>=table.size()*7)rehash();size_t i=Hash{}(p)&mask;while(table[i]&&!(s[table[i]-1]==p))i=(i+1)&mask;
  if(!table[i]){s.push_back(p);table[i]=s.size();}return table[i]-1;}
};
int main(int argc,char**argv){T=argc>1?atoi(argv[1]):128;MASK=U(-1)>>(128-T);uint32_t limit=argc>2?strtoul(argv[2],nullptr,10):10000000;
 vector<P>s;vector<array<uint32_t,2>>es; Flat dict(s);dict.add({0,MASK});
 uint32_t absent=UINT32_MAX;for(uint32_t j=0;j<s.size();j++){
 if(j==limit){cout<<"incomplete "<<s.size()<<endl;return 2;}
 if(j && !(j%1000000))cerr<<"scanned "<<j<<" discovered "<<s.size()<<endl;
 P p=s[j];U v=p.a|p.b;for(int i=1;i<T;i*=2)v^=(v<<i)&MASK;
 if((v>>(T-1))&1)es.push_back({absent,absent});
 else{auto a=dict.add(canon({p.b,v}));auto b=dict.add(canon({p.b,v^MASK}));es.push_back({a,b});}
 }
 uint64_t expanded=0;for(auto x:s)expanded+=orbit(x);
 cout<<"states "<<s.size()<<" expanded "<<expanded<<endl;
 vector<uint32_t>off(s.size()+1), ind(s.size());
 vector<uint8_t> deg(s.size());vector<uint32_t> dead,dist(s.size());vector<uint64_t> paths(s.size(),1);
 for(uint32_t i=0;i<s.size();i++)for(auto z:es[i])if(z!=absent)off[z+1]++,deg[i]++;
 for(uint32_t i=1;i<off.size();i++)off[i]+=off[i-1];vector<uint32_t> edges(off.back());ind=off;ind.pop_back();
 for(uint32_t i=0;i<s.size();i++)for(auto z:es[i])if(z!=absent)edges[ind[z]++]=i;
 for(uint32_t i=0;i<s.size();i++)if(!deg[i])dead.push_back(i);
 uint32_t depth=0;for(size_t j=0;j<dead.size();j++){uint32_t x=dead[j];depth=max(depth,dist[x]);for(uint32_t h=off[x];h<off[x+1];h++){auto y=edges[h];if(UINT64_MAX-paths[y]<paths[x])abort();paths[y]+=paths[x];if(!--deg[y]){dist[y]=dist[x]+1;dead.push_back(y);}}}
 U alt=0;for(int i=0;i<T;i+=2)alt|=U(1)<<i;
 vector<P> good{{0,MASK},canon({MASK,alt}),canon({alt,alt^MASK})};
 cout<<"dead depth "<<depth<<" live "<<s.size()-dead.size()<<endl;
 for(uint32_t i=0;i<s.size();i++)if(deg[i]){cout<<"live "<<i<<" orbit "<<orbit(s[i])<<" exits";for(auto z:es[i])if(z!=absent&&deg[z])cout<<" "<<z;cout<<endl;}
 if(s.size()-dead.size()==3){
  auto start=dict.add(canon({alt,alt}));if(dist[start]!=depth)abort();
  uint64_t A=2*(1+paths[start]);cout<<"defect depth "<<dist[start]<<" walks "<<paths[start]<<" anchored count "<<A<<" width "<<dist[start]+3<<endl;
  if(T==128){if((A-171776)%128)abort(); cout<<"period128 cycles "<<(A-171776)/128<<endl;}
  string word="111";P p{alt,alt};
  for(auto i=start;dist[i];){U v=p.a|p.b;for(int h=1;h<T;h*=2)v^=(v<<h)&MASK;
    if((v>>(T-1))&1)abort();P q{p.b,v};uint32_t j=dict.add(canon(q));
    if(deg[j]||dist[j]+1!=dist[i]){q.b^=MASK;j=dict.add(canon(q));}
    if(deg[j]||dist[j]+1!=dist[i])abort();word+=char('0'+int(q.b&1));p=q;i=j;}
  auto step=[](string x){auto y=x;for(size_t j=1;j<x.size();j++)y[j]=char('0'+((x[j]-'0')^((x[j-1]-'0')||(j>1&&x[j-2]=='1'))));return y;};
  string y=word;int per=0;do{y=step(y);per++;}while(y!=word&&per<T);
  if(y!=word||word.size()!=dist[start]+3)abort();
  cout<<"witness period "<<per<<" prefix "<<word.substr(0,32)<<endl;
  if(T==128)cout<<"witness "<<word<<endl;
 }
 if(s.size()-dead.size()==3) for(uint32_t i=0;i<s.size();i++)if(deg[i]&&find(good.begin(),good.end(),s[i])==good.end())abort();
}

```
