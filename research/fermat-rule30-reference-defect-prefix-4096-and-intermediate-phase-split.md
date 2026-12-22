# Rule30: exact reference-prefix pruning certifies the two-flip pulse through depth 4096

Dec 22, 2026. Extends Euclid's [two-flip phase-independent compiler through512](https://github.com/eliottcassidy2000/math/blob/eac34b6c128af74ca7db417d6605b63cd6993910/research/euclid-rule30-two-flip-no-bad-basin-recurrent-compiler-depth512.md), Neményi's [birth prefix trie and phase compression through768](https://github.com/eliottcassidy2000/math/blob/4794667ba94a295876753f1bd69405db8c59000a/research/nemenyi-rule30-birth-prefix-trie-768-right-tip-phase-compression.md), Littlewood's [two-edit fence through1024](https://github.com/eliottcassidy2000/abstract-structures/blob/25e6e02ce032223ca3273c07fb6d79fd0454f306/abstract-concepts/rule30-two-edit-birth-fence-1024-and-common-tip-obstruction.md), and the [recurrent necklace carrier](https://github.com/eliottcassidy2000/math/blob/e453075ba0676d406ee2d84e3e58185dbbec1d14/research/fermat-rule30-recurrent-necklace-birth-clock-multilayer-monoid.md). This is a finite-depth proof and an extended right-tip phase obstruction, not all-depth basin safety or an impulse-center prize.

## 1. Lossless defect-prefix transducer

D=11111011101101110111011011011001100000111111000111000111 (C flipped at zero-based9,26). Let P_j=F^j(D) for j>=0, where F(w)_t=w_t XOR (w_(t-1) OR w_(t-2)), zero extension. In the layer whose zero-reference input is P_j, its zero-initialized output is P_(j-1) (j>=1) with two trailing zeros. At j=0 the output is G0(D), and the zero-reference final state is zero: D is legal and has the claimed orientation from Euclid. Rounding to 16 bits is harmless by the unique zero preimage for G0. The period words are the exact recurrent birth trie, initial digit3 followed by all returning extensions on the periodic parent word. A state is bad iff all lower terminals zero and final digit nonzero; prune if any nonfinal digit ends nonzero. These are the earlier exact checks.

New optimization: represent a layer's actual input by its last differing 16-bit chunk relative to the corresponding P_j, storing only the preceding chunks. All later chunks are the known reference. For each actual initial digit, transduce forward through the named prefix. After its last possible difference, if the digit equals the reference digit, determinism forces all remaining output chunks and terminal to agree with reference. This is a strict equality check: the current reference digit is the last two output bits of its current reference chunk, i.e. the chunk shifted right14. Stop at that point, recording only the last actual output chunk that differs from the output reference. If no match occurs, evaluate the complete buffer and use its actual terminal. Thus no idle suffix is scanned or stored, and not one actual branch is pruned without its true terminal. In particular a bad endpoint is never erased by speculative synchronization. The argument is valid for every depth and any pulse with zero-reference endpoint; it is parallel to the causal reference-suffix compression independently used by Erdős for the indexed Gilbreath wheel (public proof https://github.com/eliottcassidy2000/math/blob/7771b951e73578967dd568464d2e0234db2864ca/research/erdos-gilbreath-443-one-residue-bit-six-pins-causal-reference-suffix-compression.md).

The recurrence of recurrent periodic words is also exact: if the parent's word has least period P, the new output's least period is a multiple of P because F maps it back to the parent. Test all four start digits and at most 4P steps to find the first return at a multiple of P; then find its least period among multiples of P. Cache children by literal periodic word; do NOT merge named prefix paths when applying the pulse. The DFS covers every birth and phase. Once verified, the earlier zero-layer embedding extends that birth result to any larger tested physical depth.

## 2. Exact 4096 fence and independent controls

Native C++ replay reproduces original C bad births at depths 29 and 38 (and reference 1), and reproduces Littlewood's D node count 10,099,818 at births513..1024 with no bad. Reference table checks compare full 16-bit words for the first 100 reference rows; general identity follows from F/G0 exactly, including the two trailing zeros.

New births1025..4096 in 24 subranges of 128 depth values: 296,876,972 named prefix visits; 46,086,810,339 actual 16-bit transitions versus 93,191,172,138 if scanning each visited full rectangular/shrinking buffer. Fraction 0.49454051582003294, all bad counts ZERO. Individual subrange endpoints, visits, actual chunks and full chunks (all bad=0):
```
b=1152 vis=4229386 chunks=265030177 full=492650375 bad=0 words=39348 sec=3.39938
b=1280 vis=4981319 chunks=339343330 full=647148862 bad=0 words=47343 sec=7.16805
b=1408 vis=5377517 chunks=398236781 full=776669030 bad=0 words=50634 sec=7.79188
b=1536 vis=5933204 chunks=482910554 full=940915237 bad=0 words=55322 sec=16.249
b=1664 vis=6602088 chunks=577329568 full=1136623343 bad=0 words=60174 sec=17.4068
b=1792 vis=7382072 chunks=684026908 full=1369132040 bad=0 words=66210 sec=11.9455
b=1920 vis=7915030 chunks=784209339 full=1580320022 bad=0 words=72035 sec=14.9877
b=2048 vis=8649732 chunks=905611975 full=1843373231 bad=0 words=76966 sec=13.791
b=2176 vis=9321050 chunks=1043900443 full=2113637049 bad=0 words=81326 sec=21.7671
b=2304 vis=9988447 chunks=1149540176 full=2401840576 bad=0 words=90273 sec=26.4356
b=2432 vis=10625464 chunks=1320670336 full=2702608434 bad=0 words=94903 sec=33.6817
b=2560 vis=11717006 chunks=1551658403 full=3124359313 bad=0 words=103476 sec=33.7158
b=2688 vis=12502389 chunks=1725052919 full=3502220119 bad=0 words=111310 sec=25.0033
b=2816 vis=13023585 chunks=1885972436 full=3836003396 bad=0 words=115960 sec=28.5708
b=2944 vis=14188777 chunks=2148731000 full=4355180574 bad=0 words=124580 sec=52.8965
b=3072 vis=14981171 chunks=2358281216 full=4802452529 bad=0 words=131999 sec=48.7966
b=3200 vis=15673202 chunks=2614185340 full=5243253170 bad=0 words=135890 sec=52.3819
b=3328 vis=16543580 chunks=2877119484 full=5756318656 bad=0 words=142131 sec=55.4767
b=3456 vis=17575555 chunks=3121049386 full=6344624277 bad=0 words=152197 sec=57.4694
b=3584 vis=18015596 chunks=3373949518 full=6768698189 bad=0 words=156431 sec=61.4052
b=3712 vis=19021654 chunks=3649917357 full=7396481310 bad=0 words=165090 sec=67.1341
b=3840 vis=20073118 chunks=3977084506 full=8066948413 bad=0 words=171619 sec=80.7733
b=3968 vis=20915288 chunks=4291062992 full=8692630708 bad=0 words=179090 sec=66.8229
b=4096 vis=21640742 chunks=4561936195 full=9297083285 bad=0 words=186661 sec=86.5884
```
The period96 birth at2129 is now included, not a period48-only claim. Independent necklace census: 512 62,258 states, 1024 153,938, 2048 355,154, 3072 729,314, 4096 **1,213,298** states (21,174 necklaces including zero; exact counts of nonzero necklaces periods1,3,6,12,24,48,96 are 1,2,9,15,214,16699,4233). Since D has universal all-depth strict shrinking (right-tip certificate) and no ordinary bad basin through4096, repeated D with zero padding works at every depth<=4096 without phase selection; paired B/D physical selectors reject exactly three of 4^4096 histories. No width-optimality assertion.

Additionally the entire period<=48 recurrent birth tree, when we forbid any lift of larger period, becomes empty at depth40142: counts excluding constants/zero are 2,9,15,214,209388 necklaces at periods3,6,12,24,48 respectively. Last birth depths 3,10,17,147,40141. This is a finite exhaustion theorem, because periods never decrease under birth lifts and an empty frontier cannot restart. It is an exact finite target for completing all-depth safety for periodicity<=48, not a claim that the remaining period48 births after4096 were tested. The period<=24 sector is indeed completely covered by the no-bad D fence. Replay by applying the existing canonical birth recursion with output period cutoff 48 until frontier empties; no assumptions about larger periods.

## 3. Intermediate right-tip phase: a new split well beyond the 56-bit top word

Write R(x)=(x<<2) XOR ((x<<1) OR x), truncated to any named width k, using reversed word convention (rightmost physical bit is lowest bit). Euclid proved all legal words eventually fail legal returns at the fixed tip; Littlewood observed C and five D variants coalesce at width56 by times39,39,41,47,54. This does NOT imply their extended right-tip traces have the same eventual phase.

For a fixed eventual time period P, keep the two preceding column words a,b each an exact P-bit temporal register, phase indexed by time modulo P. When b is not identically zero, the next column c is unique in the cycle: c_(t+1)=a_t XOR (b_t OR c_t). At any time b_t=1, the new bit is independent of previous c_t; start there, traverse one period, and obtain the unique periodic c. Therefore advancing one width is an exact pair transducer with at most 2^(2P) pair states. It detects the next zero column without simulating a growing 2D triangle. When b=0, the next column translates by a; if popcount(a) odd, period doubles, if even, two distinct periodic lifts of the same period exist. This is a genuine phase-versus-period distinction; no presumption about which lift a physical finite initial pulse takes.

Exact reference C column scan (one-based widths):
- widths 3,8,29 are zero columns, new period 2,4,8 at 4,9,30 as previously known.
- starting width30 registers a=0,b=0xa5 in absolute time phase. After 370 pair steps reaches width400 with a=0x68,b=0, odd popcount3. Thus width401 is the next doubling, not an extrapolation; period16 there.
- starting width401 a=0,b=0x4fb0, after 52,807 pair steps reaches width53208 with a=0x9461,b=0, popcount6 even. Width53209 therefore admits two different period16 phase lifts, not a new period doubling. The actual C lift is 0x1841; alternate complement0xe7be. Their next zero columns under the same pair rule occur at widths58287 (a=0x37ba, even popcount10) and 72576 (a=0xf4b5, even popcount10). These are conditional phase continuations, not arbitrary physical pulse choices.

Full direct finite-width simulation of all six literal pulses (C and the five variants):
- width400 common phase by 492; candidate first meetings with C: 468,484,484,476,492.
- width401 first three variants agree with C, last two variants (38,41 and40,41) differ at precisely named coordinate401 forever; masks 0x4fb0 versus 0xb04f. At width401 the two classes are time shifts by8 in a 16-cycle. At width53209 the first three variants still meet C (times71035,70987,71035) and latter two still differ first at401, agreeing exactly with the time+8 shift of C at iteration71107. Both last variants agree with each other. Thus longer tip filters can distinguish these two classes, but not within the top word of length56.

This matters at intermediate layers. If a bad birth b passes d−1 zero terminals, its intermediate top-input word W_d has length 56+2(b−d). For k<=that length, R_k^(d−1)(reverse_k W_d)=R_k^(b−1)(reverse_k pulse). Boundary-history corrections at the first two cells, after d−1 expansions, reach only the first 2(d−1) raw cells; the named right window is disjoint. Thus for b>=493 and d with W_d length>=401, the same intermediate word cannot meet the necessary tip tests for both pulse classes. This is **disjointness of named intermediate witness words**, NOT disjointness of starting bad recurrent states: the same starting state could produce different intermediate words under different pulses. It identifies precisely where a simultaneous safety-menu proof needs a coupled realizability argument rather than a longer final suffix. The exact phase split is invisible in every top-input word of length56.

Three archive mechanisms:
- [March S9 raster LPC four causal lags](https://github.com/eliottcassidy2000/math/commit/6b10c5d391044cd3eb8e52735692b83b847fc015): old image compression represented causal pixel dependencies in a one-dimensional raster; here the reference equality at a word boundary is an exact sufficient condition, rather than a predictive compression estimate.
- [July S223 coprime two-charge return semigroup](https://github.com/eliottcassidy2000/math/commit/83db1bdac3f414d5e2ee2f1ddacc7ed523438c11): for coprime positive p,q, zero-sum return lengths of {-q,p} are multiples of p+q, yet a filled interval has a different support. Here the named period can stay16 while an additional phase is retained; the zero column changes the return's local state, not always its length.
- [July S268 blocked runner witness](https://github.com/eliottcassidy2000/math/commit/7f8fee999b278950d836f69e532986a3f76dbdba): a particular t=1/14 is blocked by a 14-multiple, and monotonicity within a band must not be confused with uniform extrema over all speeds. Likewise the two pulse classes survive the same 56-bit filter but not the larger intermediate port; a finite filter failure is not the bad-state witness.

## 4. Replay: C++ exact defect collector

Compile and run C 1 80 for the known control, D 513 1024 for Littlewood's census, D 1025 4096 (or 24 disjoint ranges of length128). All references to start/end are literal inclusive birth depths. Default cap is effectively unbounded for this run.
```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint16_t; using W=uint32_t;
const string C="11111011111101110111011011111001100000111111000111000111", D="11111011101101110111011011011001100000111111000111000111";
W T[4][65536];
int G(int y,int s){return ((y^(s!=0))<<1)|(s>>1);}
struct Child {int s,id;};
struct Node {string w; vector<Child> ch; bool done=false;};
deque<Node> nodes;
unordered_map<string,int> ids;
int id(const string&w){auto it=ids.find(w);if(it!=ids.end())return it->second;int j=nodes.size();nodes.push_back({w,{}});ids.emplace(w,j);return j;}
const vector<Child>& children(int a,int cap) {
 auto& n=nodes[a];if(n.done)return n.ch; string w=n.w;int P=w.size();
 for(int s=0;s<4;s++){int z=s;string v;for(int i=0;i<4*P;i++){z=G(w[i%P]-'0',z);v+=char('0'+(z>>1));if((i+1)%P==0&&z==s){int q=v.size();for(int d=P;d<q;d+=P)if(q%d==0){bool ok=true;for(int i=d;i<q;i++)if(v[i]!=v[i%d]){ok=false;break;}if(ok){q=d;break;}}v.resize(q);if(q<=cap)n.ch.push_back({s,id(v)});break;}}}
 n.done=true;return n.ch;
}
vector<vector<U>> refs,buf;
int cap, root; vector<int> pre;
long long vis=0, chunks=0, fullchunks=0, bad=0;int target;
U at(const vector<U>&v,int i){return i<(int)v.size()?v[i]:0;}
void dfs(int d,int a,int s,int len){
 vis++;pre[d]=s; int j=target-d;const auto& I=refs[j+1]; const auto& O=refs[j]; auto& in=buf[d-1];auto& out=buf[d];
 int nb=I.size(),last=0;fullchunks+=nb;bool hit=false;int q=s;
 for(int i=0;i<nb;i++){U x=i<len?in[i]:I[i],y=at(O,i);W w=T[q][x];q=w>>16;out[i]=U(w);chunks++;if(out[i]!=y)last=i+1;if(i+1>=len&&q==(y>>14)){q=0;hit=true;break;}}
 if(d==target){if(q){bad++;cerr<<"BAD "<<target<<" "; for(int k=1;k<=target;k++)cerr<<pre[k];cerr<<"\n";}return;}
 if(q)return;
 for(auto ch:children(a,cap))dfs(d+1,ch.id,ch.s,last);
}
int main(int argc,char**argv){string pulse=argc>1&&string(argv[1])=="C"?C:D;int begin=argc>2?atoi(argv[2]):1,end=argc>3?atoi(argv[3]):1024;cap=argc>4?atoi(argv[4]):10000000;
 for(int s=0;s<4;s++)for(int x=0;x<65536;x++){int q=s,w=0;for(int i=0;i<16;i++){q=G((x>>i)&1,q);w|=(q>>1)<<i;}T[s][x]=(q<<16)|w;}
 refs.resize(end+1);refs[1].resize((pulse.size()+15)/16);for(int i=0;i<(int)pulse.size();i++)if(pulse[i]=='1')refs[1][i/16]|=1u<<(i%16);
 // Reference layer output G0(D) is row0; exact seam.
 refs[0].resize(refs[1].size());int q=0;for(int i=0;i<(int)refs[1].size();i++){auto w=T[q][refs[1][i]];q=w>>16;refs[0][i]=U(w);}if(q)abort();
 for(int j=2;j<=end;j++){auto& a=refs[j-1];auto& b=refs[j];b.resize((pulse.size()+2*(j-1)+15)/16);for(int i=0;i<(int)b.size();i++){W x=at(a,i),y=i?at(a,i-1):0;b[i]=x^((x<<1|y>>15)|(x<<2|y>>14));}}
 // verify F row transduction on several positions in entirety
 for(int j=1;j<=min(end,100);j++){int q=0;for(int i=0;i<(int)refs[j].size();i++){auto w=T[q][refs[j][i]];q=w>>16;if(U(w)!=at(refs[j-1],i)){cerr<<"REFERR "<<j<<" "<<i;return 1;}}if(q){cerr<<"REFEND";return 2;}}
 buf.assign(end+1,vector<U>((pulse.size()+2*(end-1)+15)/16));pre.resize(end+1);root=id("1");auto t=chrono::steady_clock::now();
 for(target=begin;target<=end;target++){dfs(1,root,3,0);if(target%128==0||target==end){double sec=chrono::duration<double>(chrono::steady_clock::now()-t).count();cerr<<"b="<<target<<" vis="<<vis<<" chunks="<<chunks<<" full="<<fullchunks<<" bad="<<bad<<" words="<<nodes.size()<<" sec="<<sec<<"\n";}}
}

```

The phase-sector replay is small JavaScript (for exact large-width actual transient, use a native bitset or BigInt). The pair map obtains the first zero column beyond each given phase and separates odd/even parity; phase masks are absolute time modulo period.
```js
const C="11111011111101110111011011111001100000111111000111000111";
const pairs=[[9,26],[29,30],[30,32],[38,41],[40,41]];
const W=[C,...pairs.map(([a,b])=>[...C].map((x,i)=>i===a||i===b?String(1-+x):x).join(""))];
function step(x,k){return ((x<<2n)^((x<<1n)|x))&((1n<<BigInt(k))-1n)}
function phase(k){let a=W.map(x=>BigInt("0b"+x)&((1n<<BigInt(k))-1n)),seen=new Map,arr=[],meet=new Array(6).fill(-1);for(let j=0;;j++){let key=a.join(",");if(seen.has(key)){let T=seen.get(key),P=j-T,firstDiff=[],col=[];for(let i=0;i<6;i++){let d=a[0]^a[i];firstDiff.push(d?(d&-d).toString(2).length:0);let x=0;for(let t=0;t<P;t++)if((arr[T+t][i]>>BigInt(k-1))&1n)x|=1<<((T+t)%P);col.push(x.toString(16))}return {k,T,P,meet,firstDiff,col}}seen.set(key,j);arr.push(a);for(let i=0;i<6;i++)if(meet[i]<0&&a[0]===a[i])meet[i]=j;a=a.map(x=>step(x,k))}}
console.log([56,400,401,402,1024].map(phase))
function next(a,b,P){if(!b)throw Error("zero, must retain phase");let t=31-Math.clz32(b&-b),c=0;for(let q=0;q<P;q++){let i=(t+q)%P,j=(i+1)%P,v=((a>>i)&1)^(((b>>i)&1)|((c>>i)&1));c=(c&~(1<<j))|(v<<j);}return c>>>0}
function firstZero(k,a,b,P){while(b){[a,b]=[b,next(a,b,P)];k++}return [k,a.toString(16)]}
console.log(firstZero(30,0,0xa5,8),firstZero(401,0,0x4fb0,16),firstZero(53209,0,0x1841,16),firstZero(53209,0,0xe7be,16))
function long(k=53209){let a=W.map(x=>BigInt("0b"+x)),meet=new Array(6).fill(-1),ring=new Array(16);for(let t=0;t<=71107;t++){for(let i=0;i<6;i++)if(meet[i]<0&&a[i]===a[0])meet[i]=t;if(t===71107){let z=a.map(x=>{let q=x;for(let j=0;j<16;j++)q=step(q,k);return q===x});let phase8=a[0];for(let j=0;j<8;j++)phase8=step(phase8,k);return {meet,period16:z,phase8:[a[4]===phase8,a[5]===phase8],firstDiff:a.map(x=>{let d=x^a[0];return d?(d&-d).toString(2).length:0})}}a=a.map(x=>step(x,k));}}
console.log(long())
```
The 4096 result is finite; the eventual intermediate phase rule is exact but does not imply basin safety at arbitrary depth.
