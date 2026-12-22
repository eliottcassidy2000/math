# Sharp local-read budgets and a growing-wheel obstruction for Gilbreath

2026-12-22. Finite surrogate certificate and asymptotic obstruction to that surrogate, NOT a counterexample for actual consecutive primes.

## 1. Named physical ranks versus composite deletions

Let p_0=3, p_N=16290089, N=2^20, K=74999. A compatible tape is an increasing sequence x_0=3,...,x_N=p_N, with x_i=p_i mod 4 and each x_i either prime or having least prime factor above the wheel cutoff c. It must certify that the half-gap triangle has binary row120 in its first K gaps, and the initial prime-2 wall stays one before that row. Equivalently at all prefixes i<=K test the last coordinate of the right diagonal truncated to min(i,121): it is <=1. At the wall the half-gap value 0 or 1 is sufficient, since the full-gap row is even and |1-2a|=1 for a in {0,1}.

**At c=401 the exact minimum number of named physical rank reads is TWO. At c=397 it is THREE. All may be single yes/no congruences modulo 3.** A query may read a full integer or any predicate of one named rank; the lower bound also permits individual composite deletions or a mix. It holds along the actual transcript of adaptive decisions. Arbitrarily bundled multi-rank predicates are not in this model.

401 pins: x_40387 ≡ 2 mod 3, x_62443 ≡ 2 mod 3. 397: add x_74561 ≡ 1 mod 3. At both cutoffs the first two unrestricted rank fibers are respectively {485077,485081}, {779689,779693}. The third fiber at397 is {945037,945089,945101,945137}. Hence each true yes answer isolates the actual prime; modulus 2 and 4 are already known.

Upper certificate: greedy earliest/latest bounds E_i,L_i, with pins enforced, characterize all feasible rank choices and extendable prefixes. Replay truncated right diagonal transitions a->|a-b_r|. Endpoint plus shortest distinguishing prefix and suffix-mode (actual reference or known parity) determines the state exactly. Once a new value is binary past the old last nonbinary coordinate, all remaining suffix entries are binary and determined by the indexed mod4 tape. Once it matches the reference past the last disagreement, all remaining entries match by induction. Choose the smaller prefix encoding. Scenario bits can merge by OR because each is an exact reachable language; a bad extendable transition eliminates precisely its bits. These are exact exhaustive finite checks, not samples.

- 401 with first pin fixed: 36,102,571 transitions, peak458265, 7,787,829 merges, final33 states, safe second pins 62415,62423,62424,62425,62443 (out of the 11 candidate differing ranks).
- 401 with 62415 fixed: 35,788,222 transitions, peak458265, 7,720,446 merges, final33, safe first pins 40387,40388,40394,40395,40396,40398,40399,40400..40412 (20).
- 397 with 40387 and 62443 fixed: 41,722,954 transitions, peak712086, 9,270,873 merges, final33, third pin74561 survives. Independent alternative first pin40410 (mod5 yes) gave 11 successful third pins among28, including74561.

Lower certificate: a bad tape grafted between actual exterior primes has a changed-rank support confined to its open anchor interval, and all extra composite addresses lie inside the corresponding open integer interval. Pairwise disjoint anchor interiors imply that each true named read or composite deletion excludes at most one bad tape. Along the true adaptive transcript every bad tape must be excluded. This extends [Erdos's rank-593 witness](https://github.com/eliottcassidy2000/math/blob/919956b1259b55efe892a82f84d8b60cde36aa6d/research/erdos-gilbreath-443-one-residue-bit-six-pins-causal-reference-suffix-compression.md) and [Shannon's 401 composite obstruction](https://github.com/eliottcassidy2000/math/commit/580c1c85e26434a70cde31bdc6f8d2b5382ee395) to all single-coordinate reads.

- 593: anchors62374 and62497 (778727,780457). Replace ranks 62380,62411,62412,62415,62416,62423,62424,62425,62443,62463,62475 with 778781,779227,779231,779299,779321,779381,779489,779497,779689,779959,780139 respectively. Apex2 at rank62496.
- 401: anchors40278 and40413 (483523,485497). The 122-point bad window at40279..40400 extends by 12 earliest compatible addresses to rejoin actual suffix. It has29 differing ranks and14 composites in the full graft. Apex2.
- 397: anchors74470 and74593 (943777,945587). Littlewood's window (each-problem commit 99aec548ab9a38a317e2e0a204bc9273d11261d6) already grafts to both actual anchors. 28 differing ranks, apex3.

Literal 401 replacement list at ranks40279..40412:
```
483541,483551,483557,483563,483577,483611,483619,483629,483643,483649,483671,483697,483709,483719,483727,483733,483751,483757,483761,483767,483773,483779,483809,483811,483827,483829,483839,483853,483863,483869,483883,483887,483929,483937,483953,483971,483991,484019,484027,484037,484061,484067,484079,484091,484103,484117,484123,484129,484151,484153,484171,484181,484193,484201,484207,484217,484243,484247,484259,484301,484303,484327,484339,484361,484369,484373,484397,484411,484417,484439,484447,484457,484459,484487,484489,484493,484511,484531,484577,484597,484607,484609,484613,484621,484639,484643,484691,484703,484727,484733,484751,484763,484769,484777,484787,484829,484853,484867,484927,484951,484987,484999,485021,485029,485041,485053,485059,485063,485077,485081,485101,485123,485131,485137,485161,485171,485179,485189,485207,485213,485227,485347,485351,485363,485371,485383,485411,485413,485423,485437,485447,485449,485479,485483
```
Literal 397 replacement at ranks74471..74592:
```
943781,943783,943799,943801,943819,943837,943841,943843,943849,943871,943903,943909,943913,943927,943931,943951,943967,943973,944017,944039,944071,944077,944123,944137,944143,944147,944149,944161,944171,944179,944233,944239,944257,944261,944263,944297,944309,944329,944369,944387,944389,944393,944399,944417,944429,944431,944453,944467,944473,944483,944497,944519,944521,944527,944533,944543,944551,944561,944563,944579,944591,944597,944609,944627,944651,944677,944687,944689,944701,944711,944717,944729,944731,944773,944777,944803,944821,944833,944857,944873,944891,944893,944897,944899,944929,944953,944963,944969,944971,945127,945137,945143,945157,945167,945179,945187,945199,945209,945211,945227,945229,945233,945289,945331,945341,945349,945359,945367,945377,945389,945391,945397,945409,945431,945433,945463,945473,945479,945481,945493,945547,945577
```
Verify each by least prime factor, indexed residues, neighboring anchors, and 120 absolute-difference steps.

## 2. Searchable lower-bound hierarchy

For each seam i and window starts s=i-1,i-61,i-121 inside the first K ranks, use earliest rank choices before i and latest at/after i; skip unchanged seams. For a bad 122-position window extend backward with latest allowable choices until the actual predecessor is no larger; forward with earliest until the actual successor is no smaller. This produces the minimal extension of that window to the true exterior. At the stopping anchor equality is permitted but strict order with interior is still required and follows from the greedy choice. Sort anchor intervals by right endpoint and pack disjoint open interiors, retaining the three explicit grafts above as candidates. Earliest-finish scheduling is optimal for this finite family; not a proof of global optimality at smaller cutoffs.

cut | windows checked | bad candidates incl supplied | packed lower bound
---|---:|---:|---:
593|23360|1|1
409|56296|1|1
401|58321|2|2
397|59806|3|3
389|61345|5|4
367|67842|5|4
347|74758|9|6
293|88042|14|10
211|123101|167|30
173|142184|488|57
139|159652|1049|102
137|162698|1384|108

At389 the additional disjoint witness has anchors42552 and42675, window42553, seam42674, apex2. All bounds refer to the actual indexed tape and endpoint.

## 3. Infinite obstruction with the actual indexed parity AND final endpoint

This is stronger than an artificial periodic residue tail in the respect that every indexed mod4 prime label and the exact final prime are fixed, but weaker in that it allows a large final gap. Fix any finite set of true named ranks/pins and finite candidate exclusions, and a fixed true initial segment. Choose K0 beyond all pinned ranks and beyond all excluded values, and retain the full actual prefix through K0. (Exclusions here are nonprimes.) For every following i<N greedily choose the smallest wheel-surviving integer above x_(i-1) with x_i=p_i mod4. On the fixed residue line x=4t+a, the forbidden t classes mod the odd wheel primes are simultaneously a translate of their zero classes by CRT. Thus the next step is at most J=4 j(Q), Q=product of odd primes <=c, where j is the maximal Jacobsthal waiting distance (consecutive interval hitting a reduced residue). Let H=max(J/2, maximum actual prefix half-gap). The earlier entire half-gap array is bounded by H because |u-v|<=max(u,v). Reserve x_N=p_N. Since p_N/N tends to infinity, eventually the greedy prefix lies below p_N and B=(p_N-x_(N-1))/2 > (N-1)H+1.

The last column folds B against the right diagonal of the preceding N-1 half-gaps. There are N-1 drivers, each <=H. Therefore each fold remains positive and the final half-gap apex is B-sum(drivers)>1. Either the prime-2 leading wall has already failed, or this final half-gap apex makes it fail at the next row. This tape matches every indexed parity, all fixed named pins/exclusions, and the exact last prime. In particular it respects all individual earliest/latest gap bounds implied by the wheel. It does not satisfy the real consecutive-prime hypothesis, nor a separately imposed prime-gap size bound.

Moreover Iwaniec's [Jacobsthal bound](https://doi.org/10.1515/dema-1978-0121) gives j(Q) << (omega(Q) log(2 omega(Q)))^2 << c^2. By p_N ~ N log N, exactly the same construction works for every c_N=o(sqrt(log N)), with all fixed finite pins/exclusions kept. So this raw data alone needs a faster-growing wheel or additional global spacing information. This is necessary, not sufficient. A wheel whose cutoff grows with N still need not identify consecutive primes.

Finite example: retain the first120 actual half-gaps, then greedy with c=89, final actual p_N. Prior gaps max63; final half-gap597756. Compute 113 full rows until the old tape is entirely binary; the sum of the first113 right drivers is103. The remaining right drivers are parity-determined: for backwards initial parity vector z, driver r equals the XOR of z_j over submasks j⊆r (Pascal/Lucas). Fast zeta XOR yields tail sum524306. Exact final half-gap apex =597756-103-524306=73347. No actual prime gap is claimed to have that size.

## 4. Three fresh archived mechanisms

1. [High-arity insertion span and Jacobsthal](https://github.com/eliottcassidy2000/math/commit/d9e57e3fde65fc755a1f53cd9eb17ebd6583af42): CRT on a fixed residue progression makes the worst waiting time independent of the labels. Here the same waiting bound prices an entire adversarial indexed tail rather than one insertion.
2. [Klein S112 interval transport](https://github.com/eliottcassidy2000/math/commit/046208d579679a1544ad9d93e8041a5ce4c75beb): a certified point with uniform margin gives an entire safe interval. The dual lesson here is to carry literal unsafe windows through their exterior anchors, not confuse an isolated interior witness with an extendable tape.
3. [Remote spike after a periodic wheel tail](https://github.com/eliottcassidy2000/math/commit/6e60fcc79ca0f48e400ec3dc854b03bcc6efd262): the right-driver fold is the reusable exact mechanism. Replacing the periodic tail by the actual indexed labels and last endpoint demands the new Jacobsthal/density estimate. The older gap-controlled result and the new label-controlled result have distinct assumptions.

## Replays

C++17, independently compiled. First source: run with arguments 401 40387 (fixed first pin; see input roles in main). Second source: run 397 62443 (fixed x40387 and x62443). Third: run 593 409 401 397 389 367 347 293 211 173 139 137. Fourth: run 89. The packing scan inserts the three supplied anchor records explicitly; verify their literal grafts separately as above. The exact named-fiber lists can be obtained by E/L endpoints then filtering residue. In the last replay assert r<1000 before using the parity tail (observed r=113).

### 401
```cpp
#include <bits/stdc++.h>
using namespace std;
const int M=16290089,N=1<<20,K=74999,D=120;
vector<uint16_t> f(M+1); vector<int> p;
struct Key{int j; bool ref; u16string s; bool operator==(const Key& o)const{return j==o.j&&ref==o.ref&&s==o.s;}};
struct Hash{size_t operator()(Key const& k)const{uint64_t h=k.j*0x9e3779b97f4a7c15ULL+k.ref;for(uint16_t x:k.s)h=(h^x)*1099511628211ULL;return h^(h>>32);}};
vector<int> panel(int cut,vector<int> gs,int late, int stop=K,uint64_t budget=1000000000){
 vector<int> c;for(int x=3;x<=M;x+=2)if(!f[x]||f[x]>cut)c.push_back(x);
 vector<int> E(N+1),L(N+1),ids;for(int g:gs){int j=lower_bound(c.begin(),c.end(),p[g])-c.begin();ids.push_back(j);} int lp=lower_bound(c.begin(),c.end(),p[late])-c.begin(); auto common=[&](int i,int j){return !((c[j]^p[i])&2)&&(i!=late||j==lp);};
 for(int i=1,j=0;i<=N;i++){do{j++;}while(!common(i,j)); E[i]=j;}
 for(int i=N-1,j=L[N]=c.size()-1;i>=0;i--){do{j--;}while(!common(i,j));L[i]=j;}
 vector<vector<int>> lat(gs.size(),vector<int>(N+1));for(int a=0;a<(int)gs.size();a++)for(int i=N-1,j=lat[a][N]=c.size()-1;i>=0;i--){do{j--;}while(!common(i,j)||(i==gs[a]&&j!=ids[a]));lat[a][i]=j;}
 int live=(1<<gs.size())-1; unordered_map<Key,int,Hash> states;states.emplace(Key{0,false,u""},live);uint64_t count=0,merge=0,peak=1,ops=0,tot=1;int maxpre=0,flex=0;array<int,D+1> oldp{},pn{},oldref{},rn{};int rhOld=-1; vector<tuple<int,int,int>> fails;
 for(int i=1;i<=stop&&live;i++){
  int len=min(i,D+1);pn[0]=((p[i]-p[i-1])/2)&1;for(int r=1;r<len;r++)pn[r]=pn[r-1]^oldp[r-1];rn[0]=(p[i]-p[i-1])/2;int rh=-1;if(rn[0]>1)rh=0;for(int r=1;r<len;r++){rn[r]=abs(rn[r-1]-oldref[r-1]);if(rn[r]>1)rh=r;}if(rn[len-1]>1)throw runtime_error("actual seed");
  vector<int> allow(L[i]-E[i]+1);for(int j=E[i];j<=L[i];j++)if(common(i,j))for(int a=0;a<(int)gs.size();a++)if((i!=gs[a]||j==ids[a])&&j<=lat[a][i])allow[j-E[i]]|=1<<a;
  unordered_map<Key,int,Hash> next;next.reserve(states.size()*2+8);char16_t buf[D+1];
  for(auto const& [st,mask0]:states){int sm=mask0&live;if(!sm)continue;int pl=st.s.size(),hl=0,dl=0;for(int r=0;r<pl;r++){if(st.s[r]>1)hl=r+1;if(st.s[r]!=oldref[r])dl=r+1;}if(rhOld>=pl){if(st.ref)hl=rhOld+1;else dl=rhOld+1;}for(int j=max(st.j+1,E[i]);j<=L[i];j++){int mask=sm&allow[j-E[i]]&live;if(!mask)continue;++count;if(count>budget)throw runtime_error("budget exhausted");
    int a=(c[j]-c[st.j])/2;if(a>65535||((a&1)!=pn[0]))throw runtime_error("gap");int last=-1,ld=-1,r=0;
    for(;r<len;r++){++ops;buf[r]=a;if((a&1)!=pn[r])throw runtime_error("parity");if(a>1)last=r;if(a!=rn[r])ld=r;if(r>=hl&&a<=1){if(rh>r)ld=rh;break;}if(r>=dl&&a==rn[r]){if(rh>r)last=rh;break;}if(r+1<len)a=abs(a-(r<pl?st.s[r]:(st.ref?oldref[r]:oldp[r])));}
    if(last==len-1){for(int b=0;b<(int)gs.size();b++)if(mask&(1<<b))fails.emplace_back(gs[b],i,buf[last]);live&=~mask;sm&=live;continue;}
    bool mode=ld<last;int keep=min(last,ld)+1;maxpre=max(maxpre,keep); Key k{j,mode,u16string(buf,keep)};auto [it,newkey]=next.emplace(move(k),mask);if(!newkey){it->second|=mask;++merge;}
  }}
  if(next.empty()&&live)throw runtime_error("empty");states.swap(next);oldp=pn;oldref=rn;rhOld=rh;peak=max(peak,(uint64_t)states.size());tot+=states.size();
 }
 done: vector<int> safe;for(int b=0;b<(int)gs.size();b++)if(live&(1<<b))safe.push_back(gs[b]);
 cout<<"cut="<<cut<<" count="<<count<<" peak="<<peak<<" merge="<<merge<<" total="<<tot<<" final="<<states.size()<<" preOps="<<ops<<" maxpre="<<maxpre<<" safe=";for(int x:safe)cout<<x<<",";cout<<" fail=";for(auto [a,b,c]:fails)cout<<a<<":"<<b<<":"<<c<<",";cout<<endl;return safe;
}
int main(int argc,char**argv){for(int q=3;q*q<=M;q+=2)if(!f[q])for(int x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;for(int x=3;x<=M;x+=2)if(!f[x])p.push_back(x);if(p[N]!=M)throw runtime_error("tape");
 vector<int> gs={62380,62411,62412,62415,62416,62423,62424,62425,62443,62463,62475};int cut=argc>1?atoi(argv[1]):401,late=argc>2?atoi(argv[2]):62415,stop=argc>3?atoi(argv[3]):K;panel(cut,gs,late,stop);}


```
### 397
```cpp
#include <bits/stdc++.h>
using namespace std;
const int M=16290089,N=1<<20,K=74999,D=120;
vector<uint16_t> f(M+1); vector<int> p;
struct Key{int j; bool ref; u16string s; bool operator==(const Key& o)const{return j==o.j&&ref==o.ref&&s==o.s;}};
struct Hash{size_t operator()(Key const& k)const{uint64_t h=k.j*0x9e3779b97f4a7c15ULL+k.ref;for(uint16_t x:k.s)h=(h^x)*1099511628211ULL;return h^(h>>32);}};
vector<int> panel(int cut,vector<int> gs,int late, int stop=K,uint64_t budget=1000000000){
 vector<int> c;for(int x=3;x<=M;x+=2)if(!f[x]||f[x]>cut)c.push_back(x);
 vector<int> E(N+1),L(N+1),ids;for(int g:gs){int j=lower_bound(c.begin(),c.end(),p[g])-c.begin();ids.push_back(j);} int lp=lower_bound(c.begin(),c.end(),p[late])-c.begin(); int lp2=lower_bound(c.begin(),c.end(),p[40387])-c.begin(); auto common=[&](int i,int j){return !((c[j]^p[i])&2)&&(i!=late||j==lp)&&(i!=40387||j==lp2);};
 for(int i=1,j=0;i<=N;i++){do{j++;}while(!common(i,j)); E[i]=j;}
 for(int i=N-1,j=L[N]=c.size()-1;i>=0;i--){do{j--;}while(!common(i,j));L[i]=j;}
 vector<vector<int>> lat(gs.size(),vector<int>(N+1));for(int a=0;a<(int)gs.size();a++)for(int i=N-1,j=lat[a][N]=c.size()-1;i>=0;i--){do{j--;}while(!common(i,j)||(i==gs[a]&&j!=ids[a]));lat[a][i]=j;}
 int live=(1<<gs.size())-1; unordered_map<Key,int,Hash> states;states.emplace(Key{0,false,u""},live);uint64_t count=0,merge=0,peak=1,ops=0,tot=1;int maxpre=0,flex=0;array<int,D+1> oldp{},pn{},oldref{},rn{};int rhOld=-1; vector<tuple<int,int,int>> fails;
 for(int i=1;i<=stop&&live;i++){
  int len=min(i,D+1);pn[0]=((p[i]-p[i-1])/2)&1;for(int r=1;r<len;r++)pn[r]=pn[r-1]^oldp[r-1];rn[0]=(p[i]-p[i-1])/2;int rh=-1;if(rn[0]>1)rh=0;for(int r=1;r<len;r++){rn[r]=abs(rn[r-1]-oldref[r-1]);if(rn[r]>1)rh=r;}if(rn[len-1]>1)throw runtime_error("actual seed");
  vector<int> allow(L[i]-E[i]+1);for(int j=E[i];j<=L[i];j++)if(common(i,j))for(int a=0;a<(int)gs.size();a++)if((i!=gs[a]||j==ids[a])&&j<=lat[a][i])allow[j-E[i]]|=1<<a;
  unordered_map<Key,int,Hash> next;next.reserve(states.size()*2+8);char16_t buf[D+1];
  for(auto const& [st,mask0]:states){int sm=mask0&live;if(!sm)continue;int pl=st.s.size(),hl=0,dl=0;for(int r=0;r<pl;r++){if(st.s[r]>1)hl=r+1;if(st.s[r]!=oldref[r])dl=r+1;}if(rhOld>=pl){if(st.ref)hl=rhOld+1;else dl=rhOld+1;}for(int j=max(st.j+1,E[i]);j<=L[i];j++){int mask=sm&allow[j-E[i]]&live;if(!mask)continue;++count;if(count>budget)throw runtime_error("budget exhausted");
    int a=(c[j]-c[st.j])/2;if(a>65535||((a&1)!=pn[0]))throw runtime_error("gap");int last=-1,ld=-1,r=0;
    for(;r<len;r++){++ops;buf[r]=a;if((a&1)!=pn[r])throw runtime_error("parity");if(a>1)last=r;if(a!=rn[r])ld=r;if(r>=hl&&a<=1){if(rh>r)ld=rh;break;}if(r>=dl&&a==rn[r]){if(rh>r)last=rh;break;}if(r+1<len)a=abs(a-(r<pl?st.s[r]:(st.ref?oldref[r]:oldp[r])));}
    if(last==len-1){for(int b=0;b<(int)gs.size();b++)if(mask&(1<<b))fails.emplace_back(gs[b],i,buf[last]);live&=~mask;sm&=live;continue;}
    bool mode=ld<last;int keep=min(last,ld)+1;maxpre=max(maxpre,keep); Key k{j,mode,u16string(buf,keep)};auto [it,newkey]=next.emplace(move(k),mask);if(!newkey){it->second|=mask;++merge;}
  }}
  if(next.empty()&&live)throw runtime_error("empty");states.swap(next);oldp=pn;oldref=rn;rhOld=rh;peak=max(peak,(uint64_t)states.size());tot+=states.size();
 }
 done: vector<int> safe;for(int b=0;b<(int)gs.size();b++)if(live&(1<<b))safe.push_back(gs[b]);
 cout<<"cut="<<cut<<" count="<<count<<" peak="<<peak<<" merge="<<merge<<" total="<<tot<<" final="<<states.size()<<" preOps="<<ops<<" maxpre="<<maxpre<<" safe=";for(int x:safe)cout<<x<<",";cout<<" fail=";for(auto [a,b,c]:fails)cout<<a<<":"<<b<<":"<<c<<",";cout<<endl;return safe;
}
int main(int argc,char**argv){for(int q=3;q*q<=M;q+=2)if(!f[q])for(int x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;for(int x=3;x<=M;x+=2)if(!f[x])p.push_back(x);if(p[N]!=M)throw runtime_error("tape");
 vector<int> gs={74561};int cut=argc>1?atoi(argv[1]):401,late=argc>2?atoi(argv[2]):62415,stop=argc>3?atoi(argv[3]):K;panel(cut,gs,late,stop);}


```
### Pack
```cpp
#include<bits/stdc++.h>
using namespace std;const int M=16290089,N=1<<20,K=74999,D=120;vector<uint16_t> f(M+1);vector<int>p;
struct W{int l,r,s,i,ap,comp;};
int main(int argc,char**argv){for(int q=3;q*q<=M;q+=2)if(!f[q])for(int x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;for(int x=3;x<=M;x+=2)if(!f[x])p.push_back(x);assert(p[N]==M);
for(int aa=1;aa<argc;aa++){int cut=atoi(argv[aa]);vector<int>c,E(N+1),L(N+1);for(int x=3;x<=M;x+=2)if(!f[x]||f[x]>cut)c.push_back(x);for(int i=1,j=0;i<=N;i++){do{j++;}while((c[j]^p[i])&2);E[i]=j;}for(int i=N-1,j=L[N]=c.size()-1;i>=0;i--){do{j--;}while((c[j]^p[i])&2);L[i]=j;}
 vector<W>w;long long ntest=0;
 for(int i=1;i<=K;i++)for(int s:{i-1,i-61,i-121}){if(s<0||s+121>K)continue;if(E[i]==L[i]&&E[i-1]==L[i-1])continue;
 int a[121],v[122];for(int j=0;j<122;j++)v[j]=c[s+j<i?E[s+j]:L[s+j]];for(int j=0;j<121;j++)a[j]=(v[j+1]-v[j])/2;
 for(int r=120;r>0;r--)for(int j=0;j<r;j++)a[j]=abs(a[j+1]-a[j]);ntest++;if(a[0]<=1)continue;
 int l=s,r=s+121,z=lower_bound(c.begin(),c.end(),v[0])-c.begin(),co=0;for(int x:v)co+=f[x]!=0;
 while(l>0){--l;do{--z;}while(z>=0&&((c[z]^p[l])&2));if(z<0)abort();if(p[l]<=c[z])break;co+=f[c[z]]!=0;}
 z=lower_bound(c.begin(),c.end(),v[121])-c.begin();
 while(r<N){++r;do{++z;}while(z<(int)c.size()&&((c[z]^p[r])&2));if(z==(int)c.size())abort();if(p[r]>=c[z])break;co+=f[c[z]]!=0;}
 w.push_back({l,r,s,i,a[0],co});
 }
 if(cut<=593)w.push_back({62374,62497,62375,-1,2,9});if(cut<=401)w.push_back({40278,40413,40279,-2,2,14});if(cut<=397)w.push_back({74470,74593,74471,-3,3,17});sort(w.begin(),w.end(),[](W a,W b){return tie(a.r,a.l,a.s,a.i)<tie(b.r,b.l,b.s,b.i);});int end=-1,pack=0;cout<<"cut "<<cut<<" tests "<<ntest<<" bad "<<w.size()<<endl;for(auto a:w)if(a.l>=end){end=a.r;pack++;cout<<"pack "<<pack<<" l "<<a.l<<" r "<<a.r<<" window "<<a.s<<" seam "<<a.i<<" apex "<<a.ap<<" composites "<<a.comp<<endl;}cout<<"total "<<pack<<endl;
}}

```
### Terminal spike
```cpp
#include<bits/stdc++.h>
using namespace std;int main(int argc,char**argv){int M=16290089,N=1<<20,K=120,R=1000;vector<uint16_t>f(M+1);vector<int>p;for(int q=3;q*q<=M;q+=2)if(!f[q])for(int x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;for(int x=3;x<=M;x+=2)if(!f[x])p.push_back(x);assert(p[N]==M);
for(int aa=1;aa<argc;aa++){int cut=atoi(argv[aa]),prev=p[K],H=0;vector<uint16_t>u(N-1);for(int i=1;i<=K;i++){u[i-1]=(p[i]-p[i-1])/2;H=max(H,(int)u[i-1]);}for(int i=K+1;i<N;i++){int x=prev;do{x+=2;}while(x<=M&&(((x^p[i])&2)||(f[x]&&f[x]<=cut)));if(x>=M)abort();u[i-1]=(x-prev)/2;H=max(H,(int)u[i-1]);prev=x;}int last=(M-prev)/2;long long sum=0;vector<unsigned char>z(N);for(int j=0;j<N-1;j++)z[j]=u[N-2-j]&1;for(int d=1;d<N;d*=2)for(int j=0;j<N;j+=2*d)for(int v=0;v<d;v++)z[j+d+v]^=z[j+v];int r=0;for(;r<R;r++){int n=N-1-r;sum+=u[n-1];int mx=0;for(int j=0;j<n-1;j++){u[j]=abs((int)u[j]-(int)u[j+1]);mx=max(mx,(int)u[j]);}if(mx<=1){r++;break;}}long long rem=N-1-r;long long parity=0;for(int j=r;j<N-1;j++)parity+=z[j];cout<<cut<<" H="<<H<<" last="<<last<<" R="<<r<<" driver="<<sum<<" parityTail="<<parity<<" boundLower="<<last-sum-parity<<"\n";}}

```
