# Exact 602-bit lookahead receipt for a 130,412-column Rule 30 seed; two more 256 roots closed
Rotation 106/223, 000080 tree d13b70ae876f91654b7eac8d7c7e9c72f551bce9. The source title's abstract code-shortening theme prompts exact finite branch pruning on ordinary Rule30, not a cryptographic implementation.

## 1. New short physical receipt
The preceding [130,412-column physical lower bound](https://github.com/eliottcassidy2000/math/commit/6d6d91277fa11b0f27a27579a45ea086777b84dd) can be reconstructed from just **602 active bits** in the declared 512-step lookahead decoder, target length given, starting phase fixed to 111. This extends the prior [660-bit lookahead recipe for a 14,551-column witness](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-period256-14551-sixty-four-lookahead-code.md); our witness is approximately nine times longer with smaller active payload, at the explicit price of a much larger lookahead and computation.

A cyclic period256 pair (a,b) has two complementary children c, c⊕1 if the forcing a OR b has even parity; else none. Define survive(a,b,t) to mean some t-step continuation exists, with survive(_,_,0)=true; evaluate by exact DFS without random choice. For a fixed valid witness of remaining length R, test both bit choices with horizon min(h,R−1). If both pass, record chosen bit; otherwise the surviving one is forced. On decoding, identical pair and remaining length lead to identical test, and by induction the intended path always passes. Therefore no missing choices are silently guessed. The stored code is just the bits distinguishing both-survive slots, not a Kolmogorov lower bound.

### Exact payload/time tradeoff
```
h      payload   forced      alternative test nodes     decoder nodes
0       130412        0                  130412            260824
1        66096    64316                  196507            457330
2        49374    81038                  278554            701823
4        32998    97414                  435812           1262924
8        21109   109303                  740670           2695663
16       12609   117803                 1328461           6691131
32        7019   123393                 2474028          19068985
64        3845   126567                 4719639          60913399
128       2008   128404                 9434976         213273704
256       1089   129323                19196194         794147684
512        602   129810                43440266        2966837554
```
Every decoded path compared byte-for-byte with the physical input. Payload at h512 is 0.462% of the continuation. It is not fast decoding (roughly 3 billion recursive-node tests). The SHA of decoded whole physical bit string plus LF is e8ee482717f5cc4a6d2569ce1af6a9da1a30599be4793872ffedfe0929178437, exactly the earlier witness. In the 130412 path there are 130413 distinct exact temporal pairs, no repeated pair, so the long witness itself does not certify an infinite cycle.

### The actual 602-bit code
```
00100011001010011101110001111010000001000111011101110110110011101101101110101000000111000000011100001100101010001111011001010011001010001011111010100000010111001011100100110101101001110010100000011010011010101011110100101000101111100110100100000111100110111100001010000111001000010000111110100110101101101111101110100010101101111000101010110101110101111011111111111100100010001010001100010011000101111010101001100000110100110110110110001010011001000111100110010110101111011110001110110001111111110100000110001111001010011010111011001011000010001010001010010011100110011010111110100110110100011100110100
```

Given h=512, expected continuation length130412, canonical a=b=alternating and initial physical prefix111, this code is sufficient. A compact direct C++ decoder uses survive and ext from the executable below, consuming the code only where both children pass. Reproducing table requires raw seed from the earlier hex witness file. Decode its bytes little-endian into the least significant bits first, strip three initial "111" bits in program. 
```cpp
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=__uint128_t;const U FULL=~(U)0;
struct W{U lo,hi;};inline W comp(W w){return {~w.lo,~w.hi};}
inline U prefix(U v){v^=v<<1;v^=v<<2;v^=v<<4;v^=v<<8;v^=v<<16;v^=v<<32;v^=v<<64;return v;}
inline bool ext(W a,W b,W &c){U l=a.lo|b.lo,h=a.hi|b.hi,z=l^h;if(__builtin_parityll((uint64_t)z^(uint64_t)(z>>64)))return false;U lo=prefix(l),hi=prefix(h),carry=lo>>127;if(carry)hi=~hi;c={lo<<1,(hi<<1)|carry};return true;}
bool survive(W a,W b,int d,uint64_t &nodes){nodes++;if(!d)return true;W c;if(!ext(a,b,c))return false;return survive(b,c,d-1,nodes)||survive(b,comp(c),d-1,nodes);}
int main(int argc,char**argv){ifstream f(argv[1]);string s;f>>s;s=s.substr(3);U alt=FULL/3;
 vector<int> H={0,1,2,4,8,16,32,64,128};
 #pragma omp parallel for schedule(dynamic,1)
 for(int k=0;k<(int)H.size();k++){int h=H[k];W a{alt,alt},b=a,c;uint64_t nodes=0;string code;int forced=0;for(int i=0;i<(int)s.size();i++){assert(ext(a,b,c));bool bit=s[i]=='1';W yes=bit?comp(c):c,no=bit?c:comp(c);
 int left=min(h,(int)s.size()-i-1);if(survive(b,no,left,nodes))code.push_back(s[i]);else forced++;a=b;b=yes;}
 // direct decoding
 string w;size_t ptr=0;a={alt,alt};b=a;uint64_t decnodes=0;
 for(int i=0;i<(int)s.size();i++){assert(ext(a,b,c));int left=min(h,(int)s.size()-i-1);bool z=survive(b,c,left,decnodes),o=survive(b,comp(c),left,decnodes);assert(z||o);char bit=z&&o?code[ptr++]:z?'0':'1';w.push_back(bit);a=b;b=bit=='1'?comp(c):c;}
 assert(w==s&&ptr==code.size());
 #pragma omp critical
 {cout<<"h "<<h<<" payload "<<code.size()<<" forced "<<forced<<" nodes "<<nodes<<" dec "<<decnodes<<endl;
 ofstream f("/tmp/rule30look-"+to_string(h)+".txt");f<<code<<"\n";}
 }
}

```
The table h256 and512 was obtained by changing H in this source to {256,512}; all other details identical.

## 2. Exact closure of two previously capped roots
The [previous [1000,1500) frontier](https://github.com/eliottcassidy2000/math/commit/6d6d91277fa11b0f27a27579a45ea086777b84dd) left four roots after one billion visits each. Use the same actual 256-bit packed DFS with a faster exact parity guard: before prefix-XOR scan, parity of the XOR of all four64-bit limbs of a OR b tests whether cyclic forcing is integrable. This skips work only on genuine terminal nodes. Of the two roots completed by this checkpoint:
```
band-local id     precursor     full tree nodes        total horizon  ties
45776             1176          1981481467            113910         4
43698             1264          2199997851            143420         2
```
Thus new unrestricted lower **143,420** post-defect columns. Both maxima were found by exact full-tree exhaustion, not a partial cutoff. The [143423-bit physical seed](https://github.com/eliottcassidy2000/math/blob/7631dd31257a3eeb31579198ffa35629f684b6ad/research/euclid-crypto080-rule30-period256-143420-witness.hex) is packed little-endian hex, SHA256 hex text with LF 8fae47d1538a53794e67ffadd4c2bc5077440f2734c3e7bdf6ec378dcab331f8. Raw physical bit string plus LF SHA256 0783c4a54c3adcc7d8184c0428b5743ec2d47fb9d7694b53bde9b77d5f612f05. Direct simulation: first tick128 mismatch1267, tick256 returns, either appended bit forces mismatch at256 and returns at512.
Two roots still running at the checkpoint: 23842 (1004 precursor) and31464 (1149 precursor), with increased node and depth caps. These incomplete roots and all precursors below1000 remain unresolved; no upper bound on the unrestricted 256 horizon is claimed.

## Archive links
- [Right pivot pair phase differences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-right-pivot-pair-differences-consecutive-phase-decoder.md): named adjacent XOR phase information reduces one physical read, not an unlimited lossless projection.
- [Two-lie ternary phase ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-two-lie-ternary-phase-ledger.md): keep states at their actual remaining budget; here exact remaining horizon decides which child is forced.
- [Observable forks without period growth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/rule30-observable-forks-without-period-growth.md): branch ambiguity survives pooling period data; our decoder only stores a mark when an alternate physical continuation survives the declared lookahead.
- [Earlier 660-bit lookahead](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-period256-14551-sixty-four-lookahead-code.md) supplies the comparison receipt; this is an extension down the shorter precursor band and longer observation depth, not the fixed center prize.

The 602-bit receipt pertains to the 130412-column witness, not the newer143420 witness. Exact ≥1500 cap remains39528; two large roots are pending.
