# Negative rational germ compiles every all-odd continuation of B23, with sharp finite stabilization and >30.753% blind spot

26 December 2026. The [depth-21 all-depth Haar certificate](https://github.com/eliottcassidy2000/math/commit/b381367bf6ad262b5d0e6ec7574db1e7452df0c6) yields complement >30.74% on the B23 marked word. The all-odd continuation has an especially small exact negative-rational germ. It provides an independent bounded-even-budget algorithm for **all** suffix carries on the infinite continuation, the exact earliest stabilization depths through debt 22, and a sharper high-debt envelope. Together these certify **>30.753%** ternary Haar blind spot simultaneously for every finite all-odd continuation. No ordinary positive integer realizes an infinite all-odd stream.

## 1. Rational germ and exact all-length carry specialization

Fix B=23, a=15, C=42682267 and the word w=11110110110010110101101, as in the preceding certificate. The rational 2-adic start giving endpoint -1 is
```
n_* = -(C+2^B)/3^a = -17023625/4782969 = -S/D,
D=3^14.
```
Its literal shortcut parity word is w; it reaches -1 after 22 steps, with exactly 8 even operations, then stays at -1. Substitution of n_* into any finite all-odd continuation W_t=w followed by t ones gives the same receipt -1.

For suffix debt d>=0, let the alternative suffix of W_t have a+t odds and B+t+d shortcuts. Its starting value is X=2^d n+delta. Combining affine formulas shows that delta is a carry in this bank iff, on the rational start X_* = 2^d n_* +delta, the literal shortcut word reaches -1 by time B+t+d with exactly E=B-a+d=8+d even operations. After the first hit it only accumulates odds. Conversely if the rational trajectory first hits -1 at time J with exactly E evens, append J's needed remaining ones to reach time B+t+d; its odd count is automatically a+t. Substituting the affine constant back certifies the same carry for the entire marked dyadic cylinder. The parity word is literal, not a formal modular representative, because on odd-denominator rationals integral 2-adic parity determines each shortcut and final divisibility uniquely.

In positive magnitudes put u=-X_* = (2^d S-delta D)/D. A return to magnitude 1 uses the negative shortcut u/2 on even numerator and (3u-1)/2 on odd numerator, all with fixed odd denominator D. Reverse odd steps from a magnitude >=1 use (2u+1)/3 in [1,u]; reverse evens double. Hence a successful candidate necessarily satisfies
```
1<=u<=2^E.
```
There are at most 2^E candidates on this arithmetic rational lattice, including potential negative carries; no forward word enumeration or limit on t is needed. During a forward test, if e even operations have been spent, require 1<=u<=2^(E-e), or reject. A nonterminal odd run is finite: u-1 multiplies by 3/2, so with fixed denominator its numerator's dyadic valuation decreases by one each odd step. Any run may be jumped using this valuation. Since the remaining even budget is finite, every candidate terminates at a hit or at a rigorous rejection without assuming convergence of negative Collatz.

Consequently the full stabilized bank D_d(infty) and the earliest W_t at which each carry occurs are finite exact objects:
```
t_min(delta)=max(0,J-B-d).
```
Monotonicity holds because an old carry persists under appending another odd operation. Taking the maximum t_min across all accepted delta gives the **exact** stabilization depth, not a sufficient upper bound derived from an area inequality.

## 2. Complete rational-lattice census

The native run scans all numerators in the indicated one-dimensional rational boxes through debt 22, jumping odd and even runs and applying the remaining-even cap. The original carry counts and the stabilized counts independently agree with the negative-lift stabilization bank reported in the ongoing work. The latest actual carry at debt 22 already enters at t=21, not the larger theoretical worst-case cutoff. Across debts 0..22 there is one accepted numerator for every listed distinct carry.

|debt d|N_d at W0|N_d at infinity|exact stabilization t|
|--:|--:|--:|--:|
|0|1|1|0|
|1|3|3|0|
|2|5|5|0|
|3|8|8|0|
|4|12|12|0|
|5|21|21|0|
|6|35|35|0|
|7|56|56|0|
|8|101|101|0|
|9|179|180|1|
|10|312|316|4|
|11|520|530|4|
|12|858|885|4|
|13|1399|1460|8|
|14|2255|2398|8|
|15|3618|3919|11|
|16|5719|6333|14|
|17|8909|10130|15|
|18|13706|16017|15|
|19|20780|25073|16|
|20|31161|39014|17|
|21|46198|60307|19|
|22|67781|92786|21|

The summed extra carry tariff through debt 22 is exactly
```
sum_(d=0)^22 (N_d(infty)-N_d(0))4^(-d) = 239605041/17592186044416
<0.000013620.
```
This counts new carries, not all new ternary addresses, so it is an upper bound on the actual additional exclusion. It follows from the tilted first-crossing estimate in the preceding certificate.

## 3. A much smaller universal high-debt remainder

For d>=23 use k=23 shortcut steps of the rational magnitude. Every successful trajectory spends all E=8+d evens, so its first hit of 1 cannot precede these k steps. For each prefix word of length k with o odd operations and affine constant c (negative sign in the magnitude map), a good initial u must satisfy
```
(3^o u-c)/2^k <= 2^(E-(k-o)),
u <= 2^E(2/3)^o + c/3^o.
```
Its legal initial δ values constitute a single residue class modulo 2^k, since D is odd. Along that class the u values are at distance 2^k. In an interval of this length the count is at most its length divided by 2^k plus one, independent of the residue. Sum over all 2^k words, even those not actually successful. The uniform average of (2/3)^o is (5/6)^k. The exact average of c/3^o is (1/2)((4/3)^k-1): the tth bit contributes 2^t/(3^(o_before+1)) when odd, so its average is (1/6)(4/3)^t. Thus for every d>=23,
```
N_d(infty) <= 2^(8+d)(5/6)^23 + 2^23 + ((4/3)^23-1)/2.
```
This is an envelope on the raw distinct carry count, not an independence model for the negative trajectories or relations between different prefixes. The expectation is only an exact average over all binary word labels.

Multiplying by 4^-d and summing the geometric series for all debts >=23 gives the exact bound
```
10734804158208204469 / 9937105900423855516680192
=0.00000108027470631568... <0.000001081.
```
This replaces the earlier crude large-debt charge 0.000061036. In particular it covers *all* large-debt carries of all finite all-odd continuations once; do not pay the large-debt tail again for each new endpoint.

## 4. Independent uniform shorter-ancestor certificate

For any W_t let the alternative rival have r<=a+t odd steps and time i, set u=a+t-r>=0 and p=B+t-i. A strict smaller leading multiplier requires 2^p>3^u. Its even count is E=8+u-p>=0. It follows that u<=13 (since 8>u(log2 3-1)). Equal leading multiplier requires u=p=0, E=8.

At n_*, such a candidate has negative rational magnitude N/D_u, D_u=3^(14-u), and
```
N = S*2^(-p) mod D_u.
```
To derive the congruence, use m(n)-m(n_*)=3^u(n-n_*)/2^p and m(n) integral. The original dyadic cylinder makes this equality 2-adically integral as well, so m(n_*) has reduced odd denominator dividing D_u and the displayed numerator residue. Every successful rational magnitude lies in [1,2^E] by the same reverse cap. Thus this is a finite search independent of t: test each of the 66 (u,p) pairs satisfying these inequalities including equality and its rational-lattice candidates. There are 1,160 candidates altogether. Exactly one reaches 1 with E evens: u=p=0, N=S,D_u=D, J=22. It gives the original seed, not a smaller equal-slope rival. No strict candidate survives. This independently closes the r<=a+t guard for arbitrarily long all-odd continuations without enumerating W_t or assuming any negative cycle census beyond the capped test.

## 5. Combined infinite Haar complement

Use the exact finite union h<=21 for the base word (6,622,635,078/3^21), its actual first-crossing mass for depths 22..200 and debts<=22 (<0.059333885), and its tilted residual for h>200 and debts<=22 (<0.000000360), as proved in the preceding depth-21 certificate. Add the marginal stabilized-carry mass below 0.000013620 for debts<=22. Finally use the new single all-length high-debt envelope below 0.000001081. By integer subtraction,
```
1 - 0.633117731 - 0.059333885 - 0.000000360 - 0.000013620 - 0.000001081
= 0.307533323 > 0.30753.
```
The exact unrounded lower bound is 0.30753332599738... . The finite first-passage union through 21 is retained only once. The tail is uniform over the entire increasing family W_t; countable union over all t adds no length-proportional loss because every debt's carry family estabilizes. This is a simultaneous positive Haar complement in the ternary parameter for **every finite W_t**, conditional on its compatible dyadic cylinder, not an ordinary positive integer realization of all W_t. The latter infinite dyadic cylinder is the rational negative germ n_*. Finite-size inequalities with larger leading ratio remain outside the strict affine guard.

## 6. Standalone exact computation

Native C++ for accepted rational seeds, first-hit times, and stabilization depths. Compile `g++ -O3 -march=native -fopenmp rational_germ.cpp -o rational_germ`, run `OMP_NUM_THREADS=8 ./rational_germ 22`. The numerator bound is below 2^53 at these debts; the odd-run multiplication uses 128 bits before checking the cap.

```cpp

#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;using W=__uint128_t;
const U D=4782969,S=17023625;
W p3[64];
int run(U N,int E){
 U cap=D<<E;int t=0,left=E;
 for(;;){
  if(N==D)return left==0?t:-1;
  if(N<D||N>cap)return -1;
  if(!(N&1)){
   int l=__builtin_ctzll(N);if(l>left)return -1;
   N>>=l;cap>>=l;left-=l;t+=l;
  }else{
   U diff=N-D;int l=__builtin_ctzll(diff);
   W next=(W)(diff>>l)*p3[l]+D;
   if(next>cap)return -1;
   N=(U)next;t+=l;
  }
 }
}
int main(int argc,char**argv){
 p3[0]=1;for(int j=1;j<64;j++)p3[j]=p3[j-1]*3;
 int top=argc>1?atoi(argv[1]):22;double start=omp_get_wtime();
 for(int d=0;d<=top;d++){
  int E=8+d;U mod=((S<<d)%D),L=1ULL<<E;assert(mod);
  long long n=0,original=0;int mx=-1,minhit=INT_MAX,maxhit=0;U example=0;
  #pragma omp parallel for reduction(+:n,original) reduction(max:mx,maxhit) reduction(min:minhit) schedule(static)
  for(U j=0;j<L;j++){
   U N=D+mod+j*D;if(N>D*L)continue;
   int t=run(N,E);if(t<0)continue;n++;if(t<=23+d)original++;int r=max(0,t-23-d);mx=max(mx,r);minhit=min(minhit,t);maxhit=max(maxhit,t);
  }
  cout<<d<<" "<<L<<" "<<original<<" "<<n<<" "<<mx<<" "<<minhit<<" "<<maxhit<<" "<<setprecision(6)<<omp_get_wtime()-start<<endl;
 }
}

```

Shorter-ancestor replay and exact tail ledger (JS):
```js
const S=17023625n;
let accepted=[],counts=0,pairs=0;
function sim(N,D,E){let t=0;while(true){if(N===D)return E===0?t:-1;if(N<D||N>(D<<BigInt(E)))return -1;if(N%2n===0n){if(!E)return -1;N/=2n;E--}else N=(3n*N-D)/2n;t++}}
for(let u=0;u<=13;u++){let D=3n**BigInt(14-u),M=(D+1n)/2n;for(let p=0;p<=8+u;p++){
 if(!(2n**BigInt(p)>3n**BigInt(u))&&!(u===0&&p===0))continue;
 let E=8+u-p,R=S%D;for(let j=0;j<p;j++)R=R*M%D;pairs++;
 for(let j=0n;j<1n<<BigInt(E);j++){let N=D+R+j*D;if(N>D*(1n<<BigInt(E)))continue;counts++;let t=sim(N,D,E);if(t>=0)accepted.push({u,p,E,N:String(N),D:String(D),t});}
}}
if(pairs!==66||counts!==1160||accepted.length!==1||accepted[0].u||accepted[0].p||accepted[0].t!==22)throw Error("ancestor");
const old=[1,3,5,8,12,21,35,56,101,179,312,520,858,1399,2255,3618,5719,8909,13706,20780,31161,46198,67781];
const all=[1,3,5,8,12,21,35,56,101,180,316,530,885,1460,2398,3919,6333,10130,16017,25073,39014,60307,92786];
let m=0n;for(let d=0;d<=22;d++)m+=BigInt(all[d]-old[d])*4n**BigInt(22-d);
if(m!==239605041n||m*1000000000n>=13620n*4n**22n)throw Error("marginal");
const k=23n;
let t1N=5n**k,t1D=6n**k*(1n<<14n);
let t2N=4n*(2n**k*2n*3n**k+4n**k-3n**k),t2D=3n*4n**23n*2n*3n**k;
let T=t1N*t2D+t2N*t1D,Q=t1D*t2D;
if(T*1000000000n>=1081n*Q)throw Error("large debt");
console.log({pairs,counts,accepted,marginal:String(m),largeDebtBound:Number(T)/Number(Q)});
```

## 7. Archive and next decisive test

The earlier [negative-cycle rail fresh-rival theorem](https://github.com/eliottcassidy2000/math/commit/bc7bccf0ab03b9c5409fba2668e6dc69fb50bb6d) prices inverse costs along negative integer cycles, and the [negative all-mark cost atlas](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479) audits finite negative basins. Here the exact rational germ with an odd denominator replaces a possibly long finite word and makes the all-odd continuation's carry sets literal negative magnitudes with a bounded even budget. This is an algebraic specialization, not an identification of the positive integer trajectory with its negative germ.

The new high-debt estimate uses every prefix word only as a finite partition of the candidate rational lattice, avoiding statistical independence assumptions about accepted negative orbits. A continuation with infinitely many even steps has no fixed even-tariff box of this form; recovering a useful uniform carry envelope or another rational germ with recurrent nontrivial parity is the next substantive test. No ordinary Collatz or Gilbreath proof follows.
