# Ordinary predescent-blind upper density below 30.57% via depth-23 weighted residue overlays

26 December 2026. The [ordinary/shortcut terminal transfer and global atlas](https://github.com/eliottcassidy2000/math/commit/1334c31105d370a5d207c9a628f7b98aff4705d8) gives a precise marked landing. Building on the seminar's landing-root transport and weighted inverse-density bound, we compute the **entire depth-23 minimal multiplier partition**, using sparse overlays beyond depth20, and strengthen the unconditional upper asymptotic fraction of odd starts having a finite ordinary predescent join-free ascent to
```
limsup <= 0.305697918841... < 0.3057.
```
This is one-sided. No lower density, limiting density, or Collatz conjecture is being asserted. Positive Haar measure of a fixed receipt complement is not being identified with an ordinary-integer density.

## 1. From literal first drops to a valid counting inequality

An ordinary join-free odd ascent starting at n must have last predescent Y=2z with z<n<2z, and Y !=4 mod6. Since an odd step occurred and the subsequent shortcut states stay units mod3, z=1 mod3. The immediate alternative ancestor (4z-1)/3 is valid and reaches 2z in ordinary time two or more steps (one odd raw step yields 4z). If it were smaller than n it would contradict join-free ascent. Thus n<4z/3. Also n is the least positive odd ancestor of 2z, and the drop map n->z is injective, since two such starts at the same z meet at 2z prior to descent.

For unit z let lambda_R(z) be the smallest multiplier 2^E/3^h of any valid shortcut inverse odd head of length 1<=h<=R, depending only on z mod3^R. For z divisible by 3 set it to infinity. The direct first inverse of a unit costs one or two, so lambda_R<=4/3 on units. Denote the nonincreasing pointwise limit by lambda_*.

First fix H and look at join-free starts whose first descent contains <=H odd operations. Fix R>=H. The start n is itself an inverse head of the actual drop z, and if its leading multiplier were greater than lambda_R(z), one of the menu heads would give a smaller actual positive odd ancestor of z for all sufficiently large z. That head necessarily passes through 2z in the ordinary map, contrary to join freedom. To justify this eventual comparison uniformly in the finite menu, note the inverse intercept divided by the leading multiplier is <=(3/2)^h-1 for h odd operations, by bounding every partial exponent sum below by its length. For the marked starts with h<=H and n<4z/3, this bounds their multipliers by 2 for large z and hence bounds E at each fixed h. The comparison menu for lambda_R already has bounded E (multiplier <=4/3). Therefore only finitely many distinct positive multiplier gaps occur. Strictly smaller slopes cannot be erased by the bounded affine terms when z is sufficiently large. So lambda_R is the actual starting head's leading multiplier for those sufficiently large joins. Because the actual inverse value is no larger than its strict positive multiplier times z and n>z, the bin is safe: lambda_R>1.

The injective drop transport now bounds the short-ascents count, residue class by residue class, by z <= X/lambda_R+O_H,R(1). After dividing by X/2 for odd starts, taking a limsup, then R->infinity by dominated convergence, it is bounded by
```
2 I_infty,    I_R = integral 1[lambda_R>=1] / lambda_R d Haar(z).
```
The convention infinity gives zero. Pointwise convergence holds even at lambda_*=1: all finite values then lie >=1 and the reciprocal tends to one. If lambda_*<1 the indicator is eventually zero.

The remaining starts with >H odds before their finite first descent have no drop in their first H shortcut steps. At each fixed H, for sufficiently large n in each dyadic parity cylinder this requires 3^a>=2^H. Equality is impossible at positive H. Every parity word corresponds to one residue modulo 2^H; among odd starters the first bit is fixed and the others are uniform in this finite counting limit. The binomial upper fraction tends to zero as H increases since log_3(2)>1/2. Thus the entire long-odd-count tail has limsup tending to zero. This yields the asserted all-finite-ascents upper bound without interchanging an infinite ternary residue union with ordinary integer natural density.

## 2. Exact minimum multiplier bins without a dense 3^23 array

Each valid inverse word has exponents e_i>=1, partial sums E_j and affine intercept A_j=2^e_j A_(j-1)+3^(j-1). Its endpoint residue is z=A_h 2^(-E_h) mod3^h. To mark the first unsafe read, enumerate primitive heads crossing strictly below multiplier one for the first time: E_j>floor(j log2 3) before h and E_h<=floor(h log2 3) at h. As proved in the [primitive head normalization](https://github.com/eliottcassidy2000/math/commit/deaa43d18c56f1ed81dea168f2df9724d97fca6d), the final cost must be the boundary floor(h log2 3).

For a safe new candidate at depth h there is only one possible exponent E with 1<2^E/3^h<=4/3, namely ceil(h log2 3) if it fits. Enumerate heads of this exponent with **every earlier multiplier strictly greater than this candidate**. Equality of distinct-depth multipliers is impossible by unique prime factorization. Any head failing the earlier test cannot improve the previously computed minimum. Its computed lane is therefore marked with the candidate only if it is genuinely smaller than the best label from earlier depths. All tests compare exact positive integer powers.

At h>1 there is precisely one event label: unsafe if the floor jumps by two, otherwise the safe ceiling candidate fits. This follows because alpha=log2 3 lies between 1 and 2 and 2^(2-alpha)=4/3. The same rule is implemented by checking inequalities, avoiding floating point. At h=1 both labels are enumerated.

Dense byte labels are used only through depth20. For each later depth keep a sparse set of residues on which its event label strictly improves the preceding minimum. A queried residue checks these overlays from newest to oldest, using its reductions to their moduli, then the original depth20 dense table. This is exact by induction, including duplicate head residues and overlap among distinct thresholds. Counts at a new level start by tripling the preceding counts and then transferring each actually improved residue once. It avoids scanning the 94,143,178,827 physical sites of depth23.

|depth|head words in the active event|newly improved labels stored|
|---:|---:|---:|
|21|8,199,904|1,635,424|
|22|39,993,895|7,637,624|
|23|44,368,265|8,718,757|

The complete depth23 safe bin table is:

|odd depth h giving min lambda|E|number of ternary residues|
|---:|---:|---:|
|1|2|16,284,575,124|
|3|5|1,704,355,602|
|5|8|378,974,114|
|8|13|119,745,864|
|10|16|86,375,034|
|13|21|42,126,537|
|15|24|34,814,109|
|17|27|24,587,338|
|20|32|14,546,898|
|22|35|15,275,246|

Unsafe residues number 44,056,743,352, and no-unit / infinite ones number 31,381,059,609. The entire ledger sums to 3^23 = 94,143,178,827. At depth12 the older five-bin bank is independently reproduced. At depth18 the safe residues 77,191,277/387,420,489 agree with the separate bare-safe census. Exact doubled integral at depth23 is 0.30371100704406... .

## 3. Layer-cake tail, using all rational threshold changes

For t in [1,4/3], let F_R(t) be the measure of residues admitting an inverse head of depth <=R with multiplier strictly below t. The target integral satisfies
```
I_R=1/2-F_R(1)+integral_[1,4/3] F_R(t)/t^2 dt.
```
Indeed the finite minimum on units is <=4/3, units have mass 2/3, and the reciprocal of each safe multiplier can be represented by its upper-layer integral. Passing to infinity gives
```
I_infty-I_R <= integral_[1,4/3] (F_infty(t)-F_R(t))/t^2 dt.
```
We ignore the favorable extra negative term from later unsafe sites, so this is an upper bound.

For a fixed threshold t, primitive heads at depth h have cumulative costs above or equal to the threshold on all earlier rungs and strictly below at h. A prefix-sum count DP computes their exact number by cost, truncating E above the maximum possible crossing exponent at h<=K. For R<h<=K price each counted head by 3^-h even if lanes overlap. For h>K, under the word tilt P(e)=3*4^-e, the per-lane mass at a first crossing is <=t^2 times its tilted word probability. Hence the remainder is bounded by t^2 P(tau_t>K). The same DP sums the tilted mass at first crossings and subtracts it from one.

Use K=200. There are just 84 intervals in [1,4/3] after splitting at all rational threshold values 2^E/3^h with h<=200. On the interiors the first-passage DP is constant: choose an exact rational midpoint. Integrate each middle bound by multiplying by the exact reciprocal endpoint difference; for the tilted remainder use the interval's upper endpoint squared. No real quadrature error or phase-independent approximation is involved. Endpoints have zero ordinary integration measure.

The exact doubled layer-cake correction from R23 is <0.001986911797. The native bin ledger and the following rational computation certify
```
2I_infty <0.303711007045 +0.001986911797
         <0.305697918841 +10^(-12)
         <0.3057.
```
The replay checks the final strict rational comparison directly; displayed decimal bounds are only convenient summaries.

## 4. Exact replay

Native C++ for the depth23 overlay partition (compile GCC -O3 -march=native). In the checked run the dense base vector at R20 and sparse improved-residue overlays fit on one ordinary cloud computer; no array of length 3^23 is allocated.

```cpp

#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using W=__uint128_t;
int main(int argc,char**argv){
 int R=argc>1?atoi(argv[1]):23,base=20;vector<U> p3={1};vector<int> fl={0},ce={0};
 for(int h=1;h<=R;h++){p3.push_back(3*p3.back());fl.push_back(63-__builtin_clzll(p3.back()));ce.push_back(fl.back()+1);}
 vector<uint8_t> old(1,255);array<U,256> hist{};hist[255]=1;
 vector<unordered_set<U>> overlays(R+1);vector<int> label(R+1,-1);
 auto begin=chrono::steady_clock::now();
 for(int h=1;h<=R;h++){
  U m=p3[h],prev=p3[h-1];vector<uint8_t> v;
  if(h<=base){v.resize(m);for(int i=0;i<3;i++)memcpy(v.data()+i*prev,old.data(),prev);}
  for(auto &c:hist)c*=3;
  auto update=[&](U z,int lab){int o;
   if(h<=base)o=v[z];else{
    if(overlays[h].count(z))return;
    o=old[z%p3[base]];
    for(int j=h-1;j>base;j--)if(overlays[j].count(z%p3[j])){o=label[j];break;}
   }
   if(o==lab||o==0)return;
   if(lab==0||o==255||((W(1)<<ce[lab])*p3[o] < (W(1)<<ce[o])*p3[lab])){
    hist[o]--;hist[lab]++;if(h<=base)v[z]=lab;else{assert(label[h]==-1||label[h]==lab);label[h]=lab;overlays[h].insert(z);}
   }
  };
  auto enumerate=[&](int E,int lab,U numerator,U denominator){
   U inv=(m+1)/2,invE=1,words=0;for(int j=0;j<E;j++)invE=U(W(invE)*inv%m);
   function<void(int,int,U)> dfs=[&](int j,int s,U c){
    if(j==h){assert(s==E);U z=W(c)*invE%m;update(z,lab);words++;return;}
    int rem=h-j-1;for(int e=1;e<=E-s-rem;e++){
     int s2=s+e;if(j+1<h&&((W(1)<<s2)*denominator<=W(numerator)*p3[j+1]))continue;
     if(j+1==h&&s2!=E)continue;
     dfs(j+1,s2,U(((W(c)<<e)+p3[j])%m));
    }
   };dfs(0,0,0);return words;
  };
  U unsafe=0,safe=0;
  if(h==1||fl[h]>fl[h-1]+1)unsafe=enumerate(fl[h],0,1,1);
  if(W(3)*(W(1)<<ce[h])<=W(4)*m)safe=enumerate(ce[h],h,1ULL<<ce[h],m);
  cout<<"h "<<h<<" m "<<m<<" heads "<<unsafe<<" "<<safe<<" overlay "<<overlays[h].size()<<" bins";
  for(int i=0;i<=h;i++)if(hist[i])cout<<" "<<i<<":"<<hist[i];
  cout<<" inf:"<<hist[255]<<" sec "<<chrono::duration<double>(chrono::steady_clock::now()-begin).count()<<"\n";cout.flush();
  if(h<=base)old.swap(v);
 }
}

```

Exact layer-cake integration and doubled weighted base:
```js

function gcd(a,b){if(a<0n)a=-a;return b?gcd(b,a%b):a}function rat(a,b){let g=gcd(a,b);return [a/g,b/g]}
function add(a,b){return rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}
function sub(a,b){return rat(a[0]*b[1]-b[0]*a[1],a[1]*b[1])}
function mul(a,b){return rat(a[0]*b[0],a[1]*b[1])}
function dec(a){return Number(a[0])/Number(a[1])}
function layer(R,K){
 let p3=Array.from({length:K+1},(_,h)=>3n**BigInt(h)),p4=Array.from({length:Math.ceil(K*2)+3},(_,i)=>4n**BigInt(i));let points=[[1n,1n],[4n,3n]];
 for(let h=1;h<=K;h++){let e=0;while((1n<<BigInt(e))<p3[h])e++;let n=1n<<BigInt(e);if(n*3n<=4n*p3[h])points.push([n,p3[h]])}
 points.sort((a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0);
 let uniq=points.filter((x,i)=>!i||x[0]*points[i-1][1]!==points[i-1][0]*x[1]),midSum=[0n,1n],resSum=[0n,1n];let worst=0;
 for(let i=1;i<uniq.length;i++){
  let a=uniq[i-1],b=uniq[i],midT=rat(a[0]*b[1]+b[0]*a[1],2n*a[1]*b[1]),B=Array.from({length:K+1},(_,j)=>{let e=-1;while((1n<<BigInt(e+1))*midT[1]<midT[0]*p3[j])e++;return e});
  let E=B[K],pd=p4[E],md=p3[K],mid=0n,hit=0n,dp=Array(E+1).fill(0n);dp[0]=1n;
  for(let j=1;j<=K;j++){let ndp=Array(E+1).fill(0n),pref=0n;for(let s=1;s<=E;s++){pref+=dp[s-1];if(s<=B[j]){if(pref){hit+=pref*p3[j]*p4[E-s];if(j>R)mid+=pref*p3[K-j];}}else ndp[s]=pref;}dp=ndp}
  let width=sub([a[1],a[0]],[b[1],b[0]]);
  midSum=add(midSum,mul([mid,md],width));
  resSum=add(resSum,mul(mul([pd-hit,pd],[b[0]*b[0],b[1]*b[1]]),width));
 }
 return {midSum,resSum,total:add(midSum,resSum),intervals:uniq.length-1}
}

const bins=[[1,"16284575124"],[3,"1704355602"],[5,"378974114"],[8,"119745864"],[10,"86375034"],[13,"42126537"],[15,"34814109"],[17,"24587338"],[20,"14546898"],[22,"15275246"]],m=3n**23n;
let base=[0n,1n];
for(let [h,v] of bins){let den=3n**BigInt(h),e=0;while((1n<<BigInt(e))<den)e++;base=add(base,[2n*BigInt(v)*den,m*(1n<<BigInt(e))]);}
let r=layer(23,200),correction=mul(r.total,[2n,1n]),total=add(base,correction);
if(r.intervals!==84||total[0]*10000n>=3057n*total[1])throw Error("certificate");
function fixed(p){return Number(p[0]*10n**15n/p[1])/1e15}
console.log(r.intervals,fixed(base),fixed(correction),fixed(total));
```

## 5. Scope

The original [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) use marked first hits; this proof prices ordinary terminal landings with the actual minimum multiplier. The [Bloch-style residue precision floors](https://github.com/eliottcassidy2000/math/commit/803502f32ea152c074e3b19245ef8b936f22d0ef) and [reachable-language quotient](https://github.com/eliottcassidy2000/each-problem/commit/4caded8d94a43de99519c872f93819d3d132889a) distinguish a complete state register from a refined observer; the sparse overlays here keep all relevant residues, not just counts.

The earlier depth18 layer-cake estimate reported <0.307976846. The present >200-tail charge is the same rigorous tilt mechanism, with five additional exact depth layers and far more direct overlap removed. The observed finite ordinary-blind proportion at 100m is 0.302667566..., within 0.0031 of the upper ceiling. This is not a lower density proof. A lower bound still requires a uniform estimate on actual ordinary smaller ancestors or on exceptionally deep physical inverse heads. Ordinary Collatz and Gilbreath remain open.
