# Rule 30 period-256 right-edge cap: 39,528 in the ≥1800 precursor band
Rotation 104/223, 000078 tree 56292c8d3656624742f373dca1b7a4db54dec236. Source title suggests an independent exact depth/circuit question in cellular automata.

**New exact result.** Extend the [prior ≥1850 precursor band](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-period256-14771-1850-band-optimum-and-rank-code.md), which had maximum 14,771. For every first-defect moving right-edge seed whose period-128 plateau lasts at least **1800** post-defect columns, the exact maximum period-256 horizon is now **39,528 post-defect columns**, attained with period-128 precursor length 1826. This is also an unrestricted lower bound, not a universal upper bound. The fixed center prize remains open.

## Exact full-band census
In the actual Rule30 moving right-edge coordinate, with negative addresses zero and depth zero constantly one,
 u_(t+1,j)=u_(t,j) XOR (u_(t,j−1) OR u_(t,j−2)).
As in the [exact 128 quotient](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-exact-128-post-defect-cap-phase-stabilizer-quotient.md), the first equal pair of positive-depth alternating columns defines first defect d. The cyclic integration of a OR b either fails parity or has exactly two complementary initial-bit choices. Keep one child only at a joint-period doubling, using rotation by the previous period. This is exact full-prefix orbit reduction, not a heuristic state merge.

Enumerate every 128-terminal precursor orbit with length in [1800,1850), then canonically promote one bit and use both physical choices henceforth. C++ uses an exact 256-bit pair of 128-bit words; packed prefix sums in each half have one carried parity, with no truncation except specified word size. Explicit stack, no depth or node cap reached in the completed run. Results:
```
range                   precursors  tail-tree nodes   exact maximum
[1850,2033)                  6950       133709462           14771
[1800,1850)                  6372       326480268           39528
combined >=1800             13322       460189730           39528
```
The earlier band's exact count and maximum are reproduced independently. In the added strip, all 6372 trees exhaust; initial cap20 million left just three large trees, now fully completed:
```
length1810, index2497: nodes 24275051, horizon12474
length1833, index5490: nodes111556511, horizon33715
length1826, index2090: nodes170086333, horizon39528
```
Total six achieving continuations in the completed added strip after fixing phase; all other precursors below 1800 remain unclassified.

## Physical witness and active code
The [39531-bit physical seed](https://github.com/eliottcassidy2000/math/blob/016bc001666612515d14adba26aeb9740a840b96/research/euclid-crypto078-rule30-period256-39528-witness.txt) begins 111, selecting d=2, with the following 39,528 bits giving the post-defect continuation. SHA256 (with terminal LF) df0a60f7c78f6ba845fc1e640d50ef75321e53bf12bc3dabb4860ce2ea407b4d. Direct separate Python simulation of the right-moving rule:
- at tick128 first mismatch depth1829;
- at tick256 the entire 39531-bit prefix returns;
- appending either next bit creates a mismatch at tick256, but both return at tick512.
Thus exact promotion from256 to512 at depth39531. This physical check does not assume the DFS recurrence for temporal integration.

The maximizing precursor is zero-based rank80 of190 precursors of length1826 in the canonical phase DFS (zero child first). Hence with precursor length specified, **8 bits** for rank and **3 bits** for one of six tied suffixes give an 11-bit enumerative payload in the declared decoder model. This is not a universal entropy lower bound; decoder time is large and ordinary physical seed is long.

## C++ replay
Compile with g++ -O3 -fopenmp. Run OMP_NUM_THREADS=8 ./program 1800 1850 1000000000; no cap reached. For the control run use 1850 2033 1000000000.
```cpp
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=__uint128_t;const U FULL=~(U)0;
inline U prefix(U v){v^=v<<1;v^=v<<2;v^=v<<4;v^=v<<8;v^=v<<16;v^=v<<32;v^=v<<64;return v;}
struct W{U lo,hi;};inline W complement(W w){return {~w.lo,~w.hi};}
inline bool extend(W a,W b,W &c){U lo=prefix(a.lo|b.lo),hi=prefix(a.hi|b.hi);U carry=lo>>127;if(carry)hi=~hi;if(hi>>127)return false;c={lo<<1,(hi<<1)|carry};return true;}
struct Seed{U a,b;string word;int len;};vector<Seed> seeds;string path128;int LOWER=1800,UPPER=1850;uint64_t terminal=0;
void walk128(U a,U b,int p,int d){U f=prefix(a|b);if(f>>127){terminal++;if(d>=LOWER&&d<UPPER)seeds.push_back({a,b,path128.substr(0,d),d});return;}
 U c=f<<1;bool doubles=p<128&&((c^(c>>p))&(FULL>>p));if((int)path128.size()<=d)path128.resize(d+1);
 path128[d]='0';walk128(b,c,doubles?p*2:p,d+1);if(!doubles){path128[d]='1';walk128(b,~c,p,d+1);}}
struct Frame{W a,b,c;unsigned stage;};
struct Result{uint64_t nodes=0,leaves=0;int depth=0,ties=0;bool done=true;string word;};
Result walk256(Seed s,uint64_t cap){
 W a={s.a,s.a},b={s.b,s.b},c;assert(extend(a,b,c));vector<Frame> st;st.reserve(25000);st.push_back({b,c,{},0});string path;Result r;
 while(!st.empty()){
  int d=st.size()-1;Frame &f=st.back();
  if(f.stage==0){r.nodes++;if(d>r.depth){r.depth=d;r.ties=0;r.word=path.substr(0,d);}if(d==r.depth)r.ties++;
   if(r.nodes>=cap||d>=200000){r.done=false;break;}
   if(!extend(f.a,f.b,f.c)){r.leaves++;st.pop_back();continue;}f.stage=1;
   if((int)path.size()<=d)path.resize(d+1);
   path[d]='0';W b=f.b,c=f.c;st.push_back({b,c,{},0});
  }else if(f.stage==1){f.stage=2;path[d]='1';W b=f.b,c=complement(f.c);st.push_back({b,c,{},0});}
  else st.pop_back();
 }
 return r;
}
int main(int argc,char**argv){if(argc>1)LOWER=atoi(argv[1]);if(argc>2)UPPER=atoi(argv[2]);uint64_t cap=argc>3?strtoull(argv[3],0,10):10000000;U alt=FULL/3;walk128(alt,alt,2,0);cerr<<"terminal128 "<<terminal<<" seeds "<<seeds.size()<<endl;
 atomic<uint64_t> nodes=0;atomic<int> done=0,capped=0;int best=0,bestid=-1,bestties=0;vector<int> incomplete;
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<(int)seeds.size();i++){
  Result r=walk256(seeds[i],cap);nodes+=r.nodes;if(r.done)done++;else capped++;
  #pragma omp critical
  {int total=seeds[i].len+1+r.depth;if(total>best){best=total;bestid=i;bestties=r.ties;ofstream file("/tmp/rule30p256-"+to_string(LOWER)+"-"+to_string(UPPER)+"-best.txt");file<<"111"<<seeds[i].word<<"0"<<r.word<<"\n";cerr<<"BEST "<<best<<" precursor "<<seeds[i].len<<" id "<<i<<" nodes "<<r.nodes<<" finished "<<r.done<<" ties "<<r.ties<<endl;}else if(total==best){bestties+=r.ties;}if(!r.done){incomplete.push_back(i);cerr<<"capped "<<i<<" len "<<seeds[i].len<<" depth "<<r.depth<<endl;}}
 }
 cout<<"RESULT "<<LOWER<<" "<<UPPER<<" seeds "<<seeds.size()<<" done "<<done<<" capped "<<capped<<" nodes "<<nodes<<" best "<<best<<" id "<<bestid<<" ties "<<bestties<<endl;
 for(int i:incomplete)cout<<i<<" "<<seeds[i].len<<"\n";
}

```
Direct verification of physical witness:
```python
s=open("euclid-crypto078-rule30-period256-39528-witness.txt").read().strip()
x=sum(int(b)<<i for i,b in enumerate(s));mask=(1<<len(s))-1;v=x
for t in range(1,513):
    v=(v^((v<<1)|(v<<2)))&mask
    if t in (128,256,512):
        d=x^v
        print(t,(d&-d).bit_length()-1 if d else None)
for b in (0,1):
    y=x|(b<<len(s));m=(1<<(len(s)+1))-1;v=y
    for t in range(1,513):
        v=(v^((v<<1)|(v<<2)))&m
        if t in (256,512):print(b,t,v==y)
```

## Archive connections
- [Dyadic promotion zero-run ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-dyadic-promotion-zero-run-ledger.md): parity correlations after promotion, not merely the old plateau length, govern the new long branch.
- [Edge source dyadic Cartier clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-edge-source-dyadic-cartier-clock.md): finite strips are exact periodic carriers even though growing center signal is nonlinear.
- [Period-congruent interior tubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-period-testing-congruent-dyadic-interior-tubes.md): candidate-center-period tests require keeping interior source contribution rather than projecting everything onto the edge.
- Peer [Mac Lane depth barriers](https://github.com/eliottcassidy2000/math/commit/beb71032dc8f846d00057bdeb1c8c7f31bb99f6b) and prior ≥1850 Rule30 band illustrate why extending the smaller period longest is not a sound greedy strategy. The 1826 precursor improves the older 1873 precursor by a factor exceeding two in the next horizon.

This is exact for the ≥1800 precursor band and a new lower bound for arbitrary seeds. It does not settle any Rule30 center prize.
