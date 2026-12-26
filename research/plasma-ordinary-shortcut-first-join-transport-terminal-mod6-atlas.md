# Ordinary–shortcut first-join transport: exact terminal congruence and 100-million atlas

26 December 2026. The [least-source ascent scan](https://github.com/eliottcassidy2000/math/commit/eb92ed8658308620faf9edd795f710ef38b28a5e) finds actual positive roots with no earlier smaller meeting. The ordinary map and shortcut map have different physical meeting records. There is a sharp and simple transfer: **ordinary blindness equals shortcut blindness with one terminal congruence excluded; every earlier shortcut join shifts exactly one ordinary step earlier.** An exact global scan through 100,000,000, plus independent raw replay through 10,000,000, checks the law and extends the ordinary certificate atlas.

## 1. Two physical clocks

Write T(x)=3x+1 for odd x, x/2 for even x, and S(x)=(3x+1)/2 for odd x, x/2 for even x. An S trajectory is the T trajectory with the intermediate even landing after each odd step omitted. Fix a positive odd n>1 and its finite first-descent path. A join is a visit to an original target by a positive starter m<n, not necessarily by an odd starter. For targets >=n we may equivalently use smaller odd starters (initial halving of even m remains below n). Include the full 1-2-4 cycle in the raw initial mark set and 1-2 in the shortcut case. The endpoints before first descent are the targets of interest.

If an earlier shortcut join occurs at x_j>=n, j>=1, its ordinary predecessor is always 2x_j. The smaller source reaches x_j in its shortcut trajectory, not as its initial vertex (since x_j>=n>m); its preceding shortcut step has an ordinary final halving from 2x_j, regardless of whether that shortcut was odd or even. Thus the ordinary join occurs at least one step before the ordinary time corresponding to x_j.

Conversely any ordinary join at a vertex y before descent either is an actual shortcut join on both trajectories, or has y even and the next ordinary vertex y/2 is on both shortcut trajectories. Indeed an omitted intermediate odd landing is always even, and its halving is always a shortcut target. Hence any earlier ordinary join would give a shortcut join no later than one ordinary step after it. We conclude:
```
ordinary first smaller join time = ordinary time of first shortcut join - 1
```
for every earlier shortcut join after time zero. Time-zero joins agree (an odd initial vertex cannot be an omitted even landing).

## 2. The exact terminal loss bit

Suppose an n has no smaller shortcut join before its first actual descent. If there is an ordinary join before descent, the next ordinary step must be the descent itself; every earlier ordinary join would produce an earlier shortcut join. Let Y be the last predescent vertex. It is even (an odd step cannot first go below n), with n<=Y<2n. It is an actual shortcut vertex, not an inserted odd landing: an odd starter >=n has (3x+1)/2>n. Since no smaller shortcut source reaches Y, a smaller ordinary source can reach it only as the omitted landing 3s+1 of an odd s, namely s=(Y-1)/3. This exists iff Y=4 mod 6 and is then strictly smaller than n. Such s itself provides the raw join.

Therefore the exact all-order criterion on finite actual paths is
```
ordinary predescent blind = shortcut predescent blind AND Y != 4 mod 6.
```
Equivalently the actual first-drop target Y/2 is not 2 mod 3. The converse needs no statistical model. When Y=4 mod 6 the ordinary first join is exactly one step before first physical descent, even though the shortcut word is still blind. There is no claim that every n has a finite first descent.

This also transports strict-multiplier blindness from a shortcut-blind integer that passes the terminal test to the ordinary targets. A strict rival to an inserted even landing gives a rival to its next shortcut value by appending the halving, preserving the multiplier ratio. Likewise a raw-only rival to a shortcut target gives a rival at the next shortcut value. The only exception could be the last target, but its congruence test rules out its occurrence as an odd landing at all. This statement assumes the shortcut blind spot was checked for strict slopes at all predescent targets, not merely for physically smaller sources.

## 3. Exact global atlas

By the least-source lemma, mark each odd starter's shortcut prefix up to an already marked state or its first smaller state. Do not mark the below-start state. For any later source n and any target y>=n reached by a smaller source, the least odd source reaching y must meet it before its own drop and without previously entering another marked path. Thus this partial prefix table represents precisely the needed smaller-source test for all later high targets, without storing all orbit tails. Use a bitset below 2^30 and an exact hash set above; the arithmetic overflow and loop cutoffs are checked.

|odd starts through bound|time-zero join (both)|shortcut predescent join|shortcut blind|lost at terminal mod-6 bit|ordinary blind|
|---:|---:|---:|---:|---:|---:|
|10,000,000|2,343,343|427,571|2,229,085|715,741|1,513,344|
|50,000,000|11,716,710|2,137,917|11,145,372|3,578,743|7,566,629|
|100,000,000|23,433,304|4,276,134|22,290,561|7,157,183|15,133,378|

The column denominators are 4,999,999, 24,999,999 and 49,999,999 odd seeds greater than 1. In the final row ordinary strictly predescent joins total 11,433,317. At 10m an independent full raw-map prefix marking replay gives exactly 1,513,344 ordinary blind, 1,143,312 ordinary predescent joins and agrees with the other researchers' ordinary atlas. There is one easy initialization pitfall: if the raw seed-1 cycle lacks its mark 4, the count is spuriously one too high. Both initial map cycles are marked in the supplied standalone code.

The first-join reconstruction was additionally replayed by the local mark checks at predecessor 2x_j; all 4,276,134 positive-index shortcut joins in the final row shift exactly one ordinary step earlier. The 7,157,183 shortcut-only blind roots acquire their first raw hit at the terminal predescent vertex. Of the [78 actual B23 strict-multiplier blind starts](https://github.com/eliottcassidy2000/math/commit/eb92ed8658308620faf9edd795f710ef38b28a5e), exactly 58 pass the terminal mod-6 test and are therefore genuine ordinary predescent strict-multiplier blind starts as well.

## 4. New long literal records

Through 100m the longest **ordinary** predescent blind path is n=13,421,671:
- 287 shortcuts, 181 odd shortcuts, 468 ordinary steps to first descent.
- Last predescent Y=24,670,334 (2 mod6), first drop 12,335,167.
- Actual ordinary peak 1,591,706,254,336.
- Reaches 1 after 382 shortcuts.
- Independently checked exact affine normalized carry ceiling max_j C_j/3^a_j <3. Only starters n+1,n+2 need checking for strict-multiplier blindness beyond the minimal-source scan, and their trajectories give no strict/equal hit at a predescent target. Thus this is also a genuine 468-step ordinary first-descent example resisting all strict multiplier smaller-rival certificates; no divergence.

The longest **shortcut** predescent blind path in the same finite atlas is n=63,728,127:
- 376 shortcuts, 237 odd shortcuts, 613 ordinary steps to first descent.
- Last Y=99,042,178 (4 mod6), drop 49,521,089.
- Actual raw peak 966,616,035,460.
- Raw-only smaller starter (Y-1)/3=33,014,059 joins precisely at ordinary step 612. This is the longest ordinary wait to a smaller join through the tested 100m range.
- Directly reaches 1 after 592 shortcuts. Its strict-multiplier shortcut guard has carry ceiling <5 and four checked near-above starters, no strict/equal hit before descent.

This is an explicit substantial difference between the physical ordinary and shortcut clocks, not a correction to a valid shortcut certificate. The ordinary record at 13,421,671 extends the previous 326-step order-10-million record.

## 5. Exact native replay

Compile `g++ -O3 -march=native join_atlas.cpp -o join_atlas`. Run `./join_atlas 100000000` for shortcut-derived ordinary census, and `./join_atlas 10000000 raw` for independent ordinary-map count. The raw max-join and shortcut min-source semantics have separate clocks and do not assume a Markov average.

```cpp

#include <bits/stdc++.h>
using namespace std; using U=uint64_t;
struct Marks{
 static constexpr U K=1ULL<<30;
 vector<U> b=vector<U>(K/64);unordered_set<U> high;
 bool has(U x)const{return x<K?((b[x>>6]>>(x&63))&1):high.count(x);}
 void set(U x){if(x<K)b[x>>6]|=1ULL<<(x&63);else high.insert(x);}
};
U step(U x,bool raw){if(!(x&1))return x/2;if(x>(UINT64_MAX-1)/3)abort();return raw?3*x+1:(3*x+1)/2;}
struct Rec{U n=0,drop=0,last=0,peak=0;int steps=0,odd=0,ordinary=0;};
void printRec(const char*name,Rec r){cout<<name<<" "<<r.n<<" "<<r.steps<<" "<<r.odd<<" "<<r.ordinary<<" "<<r.peak<<" "<<r.last<<" "<<r.drop<<"\n";}
int main(int argc,char**argv){
 U limit=argc>1?stoull(argv[1]):100000000;bool raw=argc>2&&string(argv[2])=="raw";
 Marks marked;marked.set(1);marked.set(2);if(raw)marked.set(4);U time0=0,join=0,blind=0,terminal=0,trans=0,highPeak=0;Rec best,bs,br,rawwait;U rawAdvance=0,rawJoinTimeSum=0,rawJoinCount=0;U path[4096];
 auto begin=chrono::steady_clock::now();
 for(U n=3;n<=limit;n+=2){
  U x=n,peak=n,last=0;int j=0,odd=0;
  while(x>=n&&!marked.has(x)){
   if(j==4096)throw runtime_error("cap");path[j++]=x;last=x;odd+=(x&1);peak=max(peak,x);x=step(x,raw);
  }
  if(!raw&&j>0){
   int ord=j+odd;
   if(x>=n){
     U y=2*x; bool earlier=marked.has(y);
     if(y%6==4){U u=(y-1)/3;earlier=earlier||u<n||marked.has(u);}
     int time=ord-earlier;rawAdvance+=earlier;rawJoinTimeSum+=time;rawJoinCount++;
     if(time>rawwait.ordinary)rawwait={n,x,y,peak,j,odd,time};
   }else if(last%6==4){int time=ord-1;rawJoinTimeSum+=time;rawJoinCount++;if(time>rawwait.ordinary)rawwait={n,x,last,peak,j,odd,time};}
  }
  for(int i=0;i<j;i++)marked.set(path[i]);
  trans+=j;highPeak=max(highPeak,peak);
  if(!j)time0++;
  else if(x>=n){join++;if(j>br.steps)br={n,x,last,peak,j,odd,raw?j:j+odd};}
  else{
   blind++;bool extra=!raw&&last%6==4;terminal+=extra;
   int ord=raw?j:j+odd;
   if(j>bs.steps)bs={n,x,last,peak,j,odd,ord};
   if(!extra&&ord>best.ordinary)best={n,x,last,peak,j,odd,ord};
  }
  if(n+1==10000000||n+1==50000000||n+1==100000000||n+1==limit){
   cout<<(raw?"raw":"shortcut")<<" "<<n+1<<" starts "<<(n-1)/2<<" time0 "<<time0<<" join "<<join<<" blind "<<blind<<" terminal "<<terminal<<" ordinaryblind "<<blind-terminal<<" ordinaryprejoin "<<join+terminal<<" transitions "<<trans<<" peak "<<highPeak<<" high "<<marked.high.size()<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-begin).count()<<"\n";
   printRec("longest_ordinary_blind",best);printRec("longest_map_blind",bs);printRec("longest_map_join",br);if(!raw){printRec("longest_reconstructed_raw_join",rawwait);cout<<"rawAdvanced "<<rawAdvance<<" rawJoinTimeSum "<<rawJoinTimeSum<<" rawJoinCount "<<rawJoinCount<<"\n";}cout.flush();
  }
 }
}

```

Additional direct BigInt trajectory checks for the two records:
```js
function orbit(x,stop){let n=x,j=0,a=0,c=0n,p2=1n,p3=1n,seen=new Set,out=[];
 while(true){if(seen.has(x))throw Error("repeat");seen.add(x);out.push({x,j,a,c,p2,p3});if((stop&&x<n)||x===1n)return out;
 if(x%2n){x=(3n*x+1n)/2n;c=3n*c+p2;p3*=3n;a++}else x/=2n;p2*=2n;j++;}
}
for(let N of [13421671,63728127]){let n=BigInt(N),r=orbit(n,true),pre=r.slice(0,-1),M={c:0n,p3:1n};
 for(let x of pre)if(x.c*M.p3>M.c*x.p3)M=x;
 let upper=(M.c+M.p3-1n)/M.p3,map=new Map(pre.map(x=>[String(x.x),x]));
 for(let m=n+1n;m<n+upper;m++)for(let q of orbit(m,false)){let p=map.get(String(q.x));if(p&&q.p2*p.p3<=p.p2*q.p3)throw Error("near-above collision");}
 console.log(N,r.at(-1).j,r.at(-1).a,String(r.at(-1).x),String(pre.at(-1).x),String(upper),orbit(n,false).at(-1).j);
}
```

## 6. Archive lenses and boundary

The [October stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) stop at a named frontier before measuring current; our finite prefix ledger stops at the first *smaller* source or its own drop. The [first-hit handoffs](https://github.com/eliottcassidy2000/math/commit/0915fc128199b846b5accd93d10aec1342afab8d) likewise distinguish a first actual join from an eventual merged path. The [Gilbreath staircase address-survival card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) documents a related loss of a marked intermediate location under folding. It is a structural comparison, not a theorem about consecutive primes.

The exact terminal-modulus bit explains why ordinary and shortcut Atlas counts must not be interchanged. None of these finite ranges shows a limiting density, and neither Collatz nor Gilbreath is proved. Next: characterize the terminal modulus distribution analytically under the no-earlier-join marked condition, rather than treating the last drop as an independent uniform residue.
