# Seventy-eight actual B23 starts resist every predescent smaller-join and strict-multiplier certificate

26 December 2026. The [physical first-descent example 17,814,639](https://github.com/eliottcassidy2000/each-problem/commit/9d02aa5a9fbc066b19bd7f13e92958cf144d00b5) and the [positive ternary Haar blind spot](https://github.com/eliottcassidy2000/math/commit/b381367bf6ad262b5d0e6ec7574db1e7452df0c6) concern distinct things. Here an independent, no-orbit-cache scan finds **78 actual positive odd integers among the first 256 starts of the same B23 dyadic cylinder**. Every one has no smaller positive integer joining at any target before its first physical descent, and no distinct strict-multiplier word to those targets at any inverse depth. All 78 demonstrably reach 1. The finite proportion 78/256=30.46875% is not a density theorem or a consequence of the Haar measure estimate.

## 1. First-descent reduction and memory-bounded simultaneous scan

Let S be the usual shortcut map on positive integers: even x maps to x/2, odd x to (3x+1)/2. For an odd starter m, its ascent segment consists of all successive states from m through the state just before its first strict drop below m. We verify a finite stopping time for every scanned source; no assumption of general convergence is needed.

**Minimal-source lemma.** If a target y>=n is visited by any positive integer m<n, then it is visited during the ascent segment of some odd source s<n. Proof: choose the least positive integer visiting y. It must be odd (unless it is 1, which cannot visit y>2), since dropping the initial even steps gives a smaller source that still visits y. If this least odd source encounters a state smaller than itself before reaching y, that smaller state is another source, contradiction. Thus its trajectory remains >=its start until y is reached. This reasoning is just leastness and deterministic continuation, not an assumption on trajectories outside the finite scan.

For a finite marked list of candidates n, collect every target on each candidate's ascent segment, keeping its order. Scan odd starters up to their largest n, **only until their first strict descent**. For each target encountered record the minimum odd starter and its hit index. The lemma proves completeness for earlier smaller joins even though we never traverse beyond the first descent and store no previous trajectory cache. One thread-local target table per worker and an exact min-reduction suffice; memory depends on the marked target bank, not on the scanned source range. The residue prefilter in the code merely skips map lookups at impossible target low bits.

This is a more general algorithm than scanning one specified starter with a memoized inverse tree. It can simultaneously certify the minimal source of every marked predescent target. It does not show that every starting n has a finite stopping time.

## 2. Exact ordinary scan

The B23 residue is n=1037423 mod 2^23. Take n=1037423+j*8388608 for j=0,...,255 (largest 2,140,132,463). Generate their entire actual predescent segments (7,168 distinct targets). Scan every odd source from 3 to 2,140,132,463 inclusive, **1,070,066,231 starts and 6,404,676,011 exact shortcut transitions**. Every scanned odd source has a first drop, longest first-drop index 433 in this finite range. Largest value seen 3,562,942,561,397,226,080, strictly below the safe 64-bit odd-update overflow limit; the code checks overflow rather than wrapping. 78 of the 256 marked starts have minimum source equal to the candidate at every predescent target. The other 178 have an explicit earlier smaller source and hit indices.

## 3. Turning physical blindness into strict-multiplier blindness

For a target at receipt j with a odds and nonnegative affine constant C, y=(3^a n+C)/2^j. Any alternative word of length L, r odds and intercept C'>=0 with strict smaller leading ratio 2^L 3^a/(2^j 3^r)<1 has seed
```
m=(2^L y-C')/3^r < n+C/3^a.
```
Consequently on each such ordinary n, possible strict rival seeds lie in a **finite interval** independent of inverse depth. All smaller seeds are excluded by the ascent scan. n itself has no alternative predescent hit time, since its exact finite orbit reaches 1 without repeating any earlier state. Check each positive integer strictly between n and n+ceil(max_j C_j/3^a_j). Across all 78 candidates there were just **189 additional starters** to check (including even starters). Direct exact trajectories to 1 and affine slope comparison at each target found no strict or equal-slope collision. Thus all 78 are actual strict-multiplier blind spots across their entire predescent target bank, not merely through a cutoff on inverse depth. This is NOT the same as checking a finite parity/trit word and extrapolating it to all ordinary lifts.

An equal-leading word with a physically smaller seed is already excluded by no smaller join; the extra 189 checks also found no larger-seed equal-slope join in that narrow interval. We do not assert that no distant larger starter of equal slope reaches a target (such a starter is not a smaller rival).

The first-drop histogram across the 78 is
```
24:48, 26:11, 27:11, 29:2, 32:3, 34:1, 45:1, 46:1.
```
The longest blind ascent in this bank is n=722,457,711, first drop 704,610,352 at shortcut 46, reaching 1 at shortcut 185. No smaller start intersects any of its first 46 states, and the strict-slope enlargement of its candidate interval has only three additional starts. This extends the previously checked example substantially in both size and predescent length.

Exact accepted list, with first-descent time, lower target, total shortcuts to first 1, and ceiling of max additive carry:
|n|first drop index|drop|to 1|carry ceiling|
|--:|--:|--:|--:|--:|
|17814639|27|17140700|97|4|
|42980463|24|36759538|173|3|
|68146287|26|43712174|104|4|
|93312111|24|79806259|120|3|
|193975407|24|165899701|99|3|
|210752623|24|180248608|226|3|
|219141231|32|177905485|177|5|
|244307055|24|208946422|147|3|
|294638703|24|251993143|128|3|
|319804527|32|259626994|152|4|
|361747567|24|309388771|81|3|
|370136175|27|356133628|173|4|
|395301999|24|338086585|162|3|
|470799471|26|301992500|83|4|
|495965295|24|424180027|148|3|
|512742511|24|438528934|175|3|
|546296943|24|467226748|191|3|
|571462767|32|463930768|145|5|
|596628591|24|510273469|218|3|
|646960239|24|553320190|150|3|
|663737455|24|567669097|126|3|
|672126063|26|431132663|280|4|
|697291887|24|596366911|242|3|
|722457711|46|704610352|185|4|
|747623535|24|639413632|139|3|
|772789359|27|743554117|155|4|
|797955183|24|682460353|201|3|
|814732399|24|696809260|109|3|
|848286831|24|725507074|133|3|
|873452655|26|560272826|163|4|
|890229871|45|578825282|163|5|
|898618479|24|768553795|98|3|
|923784303|34|562467038|274|4|
|948950127|24|811600516|149|3|
|965727343|24|825949423|168|3|
|999281775|24|854647237|214|3|
|1024447599|29|739268942|214|4|
|1041224815|27|1001834443|195|4|
|1049613423|24|897693958|203|3|
|1074779247|26|689412989|157|4|
|1099945071|24|940740679|146|3|
|1116722287|24|955089586|127|3|
|1150276719|24|983787400|184|3|
|1175442543|27|1130974606|173|4|
|1200608367|24|1026834121|181|3|
|1225774191|27|1179402167|189|4|
|1250940015|24|1069880842|143|3|
|1267717231|24|1084229749|162|3|
|1276105839|26|818553152|116|4|
|1301271663|24|1112927563|181|3|
|1343214703|26|861599873|113|4|
|1351603311|24|1155974284|140|3|
|1376769135|29|993513638|186|4|
|1401934959|24|1199021005|121|3|
|1452266607|24|1242067726|113|3|
|1477432431|26|947693315|251|4|
|1494209647|27|1437682493|232|4|
|1552929903|24|1328161168|148|3|
|1578095727|27|1518395095|132|4|
|1603261551|24|1371207889|202|3|
|1628427375|27|1566822656|107|4|
|1653593199|24|1414254610|202|3|
|1678759023|26|1076833478|153|4|
|1703924847|24|1457301331|218|3|
|1720702063|24|1471650238|118|3|
|1754256495|24|1500348052|134|3|
|1804588143|24|1543394773|199|3|
|1854919791|24|1586441494|245|3|
|1880085615|26|1205973641|237|4|
|1905251439|24|1629488215|134|3|
|1955583087|24|1672534936|115|3|
|1980748911|27|1905815584|112|4|
|2005914735|24|1715581657|188|3|
|2022691951|24|1729930564|158|3|
|2031080559|27|1954243145|139|4|
|2056246383|24|1758628378|242|3|
|2081412207|26|1335113804|196|4|
|2106578031|24|1801675099|134|3|

## 4. Standalone finite scan (C++)

Compile `g++ -O3 -march=native -fopenmp predescent_scan.cpp -o predescent_scan` then run `OMP_NUM_THREADS=8 ./predescent_scan 256`. The scan includes exact step and cutoff checks. The previous 64-start run independently agrees on that initial subbank (16 blind starts, 264,759,863 scanned sources).

```cpp

#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;
U step(U x){if(x&1){if(x>(UINT64_MAX-1)/3)abort();return (3*x+1)/2;}return x/2;}
struct Candidate{U n;vector<U> pre;U drop;};
int main(int argc,char**argv){
 int K=argc>1?atoi(argv[1]):64;vector<Candidate>A;vector<U> all;
 for(int i=0;i<K;i++){U n=1037423ULL+(8388608ULL*i),x=n;vector<U> p;
 do{p.push_back(x);x=step(x);if(p.size()>100000)abort();}while(x>=n);
 A.push_back({n,p,x});all.insert(all.end(),p.begin(),p.end());}
 sort(all.begin(),all.end());all.erase(unique(all.begin(),all.end()),all.end());
 unordered_map<U,int> id;id.reserve(all.size()*2);vector<uint8_t> filter(1<<16);
 for(int j=0;j<(int)all.size();j++){id[all[j]]=j; filter[all[j]&65535]=1;}
 const auto& idx=id;
 int T=omp_get_max_threads();U limit=A.back().n; vector<vector<pair<U,int>>> best(T,vector<pair<U,int>>(all.size(),{UINT64_MAX,INT_MAX}));
 uint64_t transitions=0,starts=0,maxPeak=0;int maxStop=0,failed=0;
 double start=omp_get_wtime();
 #pragma omp parallel for schedule(static) reduction(+:transitions,starts,failed) reduction(max:maxPeak,maxStop)
 for(U s=3;s<=limit;s+=2){
  auto &out=best[omp_get_thread_num()];U x=s;int j=0;starts++;
  do{
   if(filter[x&65535]){auto it=idx.find(x);if(it!=idx.end() && s<out[it->second].first)out[it->second]={s,j};}
   maxPeak=max(maxPeak,x);x=step(x);j++;if(j>100000){failed++;break;}
  }while(x>=s);
  maxStop=max(maxStop,j);transitions+=j;
 }
 vector<pair<U,int>> result(all.size(),{UINT64_MAX,INT_MAX});for(auto &r:best)for(int j=0;j<(int)r.size();j++)result[j]=min(result[j],r[j]);
 cout<<"starts "<<starts<<" transitions "<<transitions<<" maxStop "<<maxStop<<" peak "<<maxPeak<<" failures "<<failed<<" targets "<<all.size()<<" sec "<<omp_get_wtime()-start<<"\n";
 assert(!failed);
 int blind=0;
 for(auto&t:A){U minroot=t.n;int at=-1,rstep=-1;for(int j=0;j<(int)t.pre.size();j++){auto q=result[idx.at(t.pre[j])];if(q.first<minroot){minroot=q.first;at=j;rstep=q.second;}}
 bool good=minroot==t.n;if(good)blind++;
 cout<<t.n<<" "<<t.pre.size()<<" "<<t.drop<<" "<<minroot<<" "<<at<<" "<<rstep<<" "<<good<<"\n";
 }
 cout<<"blind "<<blind<<"\n";
}

```

Independent BigInt check of the 78 accepted roots and their near-above rival intervals (standalone JS):
```js
const vals=[17814639,42980463,68146287,93312111,193975407,210752623,219141231,244307055,294638703,319804527,361747567,370136175,395301999,470799471,495965295,512742511,546296943,571462767,596628591,646960239,663737455,672126063,697291887,722457711,747623535,772789359,797955183,814732399,848286831,873452655,890229871,898618479,923784303,948950127,965727343,999281775,1024447599,1041224815,1049613423,1074779247,1099945071,1116722287,1150276719,1175442543,1200608367,1225774191,1250940015,1267717231,1276105839,1301271663,1343214703,1351603311,1376769135,1401934959,1452266607,1477432431,1494209647,1552929903,1578095727,1603261551,1628427375,1653593199,1678759023,1703924847,1720702063,1754256495,1804588143,1854919791,1880085615,1905251439,1955583087,1980748911,2005914735,2022691951,2031080559,2056246383,2081412207,2106578031];
function orbit(x,stop){let n=x,j=0,a=0,c=0n,p2=1n,p3=1n,seen=new Set,out=[];
 while(true){if(seen.has(x))throw Error("repeat");seen.add(x);out.push({x,j,a,c,p2,p3});
  if((stop&&x<n)||x===1n)return out;
  if(x%2n){x=(3n*x+1n)/2n;c=3n*c+p2;p3*=3n;a++}else x/=2n;
  p2*=2n;j++;if(j>100000)throw Error("cutoff");
 }}
let checked=0;
for(let N of vals){let n=BigInt(N),r=orbit(n,true),pre=r.slice(0,-1),M={c:0n,p3:1n};
 for(let x of pre)if(x.c*M.p3>M.c*x.p3)M=x;
 let upper=(M.c+M.p3-1n)/M.p3,map=new Map(pre.map(x=>[String(x.x),x]));
 let trajectory=orbit(n,false);
 for(let m=n+1n;m<n+upper;m++){let z=orbit(m,false);checked++;
  for(let q of z){let p=map.get(String(q.x));if(!p)continue;
   if(q.p2*p.p3<=p.p2*q.p3)throw Error("strict or equal collision");
  }
 }
 console.log(N,r.at(-1).j,String(r.at(-1).x),trajectory.at(-1).j,String(upper));
}
if(checked!==189)throw Error("near-above checks");
```

## 5. Interpretation and next question

The [first-shared cooling point](https://github.com/eliottcassidy2000/math/blob/b4719678c5f122e17989418789fba27de935d527/research/collatz-signed-cooling-first-shared-point.md) and [meeting-height barrier](https://github.com/eliottcassidy2000/math/blob/b4719678c5f122e17989418789fba27de935d527/research/littlewood-square-sum-collatz-join-meeting-height-barrier.md) separate first meetings from eventual orbit mergers. The present least-source lemma makes this separation computationally useful: it avoids tracking all tails of billions of ordinary starts. The [same-address descent budget card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) emphasizes preserving the literal affine intercept, used here to convert an all-depth search on a known positive integer into a finite interval.

These finite blind starts all actually descend and reach 1. Their existence rules out any approach claiming a strictly earlier smaller-join certificate at every positive integer, but not approaches that use its first descent or later orbit. The crucial difference from the positive-Haar set is finite ordinary trajectories: the scans make no assertion about their asymptotic proportion in a nested dyadic cylinder, infinite all-odd extensions, or ordinary Collatz convergence beyond the verified finite range. Gilbreath remains open.
