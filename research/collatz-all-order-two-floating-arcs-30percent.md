# Full .30 two-floating-arc Collatz first-descent theorem, independent finite-height bridge

2026-12-27. This closes the width-.30 two-component target left by the [width-.15 all-height proof](https://github.com/eliottcassidy2000/math/commit/580b2a10e7ee249260cb3c12d335240377787b53), independently of a concurrent collaborator's larger finite-height cutoff and single-ladder route.

Let beta=log_2 3, delta=beta-1, r>=1, k=ceil(beta*r), b_j=max(j,floor(beta*j-a)), any a in [0,1]. Allow backward shifts by one on a selected subset of ranks j whose phases {beta*j-a} are contained in a common union of at most two arbitrarily placed circular arcs of combined length <=.30. Require i_j strictly increasing and j<=i_j<=floor(beta*j). **Every positive realization descends for the first time at k, except seed1,r1.** Jointly legal adjacent shifts are allowed. This is a restriction on first-critical-crossing itineraries, not unrestricted Collatz.

## Prefix threshold join instead of computing all possible residues

The physical and modular identities are in the [signed gap100 proof](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2) and [single arc theorem](https://github.com/eliottcassidy2000/math/commit/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865). For r>=m=64 the lower L0=floor(beta*(m-1))-1=98 bits of the seed depend only on the first m marks, since later legal marks cannot enter those bits. Their residue is U+sum_{selected j}3^(-j-1)2^(b_j-1) mod 2^L0, U the unedited residue.

As in the .15 proof, sweep all cut patterns and quantize phases with outward 128-bit atanh logs, F=2^32. Test the two-largest-gap criterion on actual selected phases with integer width allowance .30 F+4; this strictly overcovers possible rounding. For the finite threshold X=10^22, split ranks chronologically at h=floor(m/2). Enumerate all supports within each half satisfying its own two-arc cover test (necessary), also enforcing strict-increase constraints within that half. On the right, allow the first rank to shift provisionally as if the preceding rank shifted; retain both seam bits, then check the cross-seam implication exactly when joining. No individually legal restriction is imposed.

Let M=2^L0 and b=bitlength(X), so a residue interval of length <=X lies in at most two consecutive cyclic buckets of width 2^b. Put every right-half modular contribution in its high-bit bucket, identified by z_R>>b. For each left contribution, compute t=-(U+z_L) mod M. Examine just bucket floor(t/2^b) and its cyclic successor. Test exact total residue z in 1..X, seam, and combined two-largest-gap width. This avoids sorting entire banks or geometric range trees and inspects every possible low positive residue, including wraparound. Since X<M, each retained value is one actual seed, not an unresolved congruence class. Directly run that seed until its first multiplier crossing (tracking 2^k and 3^r exactly) and test strict descent.

Independent replay: m64, L0=98, X=10^22:
- left supports 4,233,970, right 10,058,547 aggregated over cuts; maximum banks 107,642 / 191,762.
- 77,703 bucket candidate comparisons, 20,974 exact residue hits, 630 combined-legal hits, **394 distinct seeds**, minimum 30639110943436894767.
- all 394 descend at actual first coefficient crossing; maximal 189 shortcut steps.
- auxiliary m31, L46, X78336: 7,905/35,699 half words, zero hits.
For r<64, the convergent 485/306 with R128 yields failure x<78336. Independently run all 39,167 odd x=3..78335: zero first-crossing failures, maximum 135 steps. Even seeds descend immediately and seed1 is the exception. Thus all allowed realizations with x<=10^22 have first descent, whatever r.

This also closes all r<=36,000,000,000: the convergent denominator q=137528045312 exceeds 2R, and 2Rq<10^22. A failure x<C/(2^k-3^r) would satisfy x<2Rq (from |beta-p/q|<1/q^2). Any remaining failure therefore has x>10^22 and r>36e9.

## Factor count: exact endpoints at small scales, incremental grid DP at large scales

Use the mandatory-endpoint bound A(n,.30) proved and replayed in the .15 proof, with n=ceil(.631(L+2))+1 for an L-bit window. For one arc name first endpoint i, and for two arcs name first start i, first last p and second first j. The maximal second endpoint q is determined by remaining width. Each true two-arc support is counted by at least the two ordered arc names, and forced first endpoints lower its weight. Quantized circular phase order is determined by n, independent of translating the cut. A(n,.30) is a nondecreasing upper count for n<=300.

At large n, the bound on an approximate q-grid through two arcs is <=.30q+2+4q|q delta-p|. Using exact outward 128-bit ln2/ln3 intervals, the following integer capacities B_q are verified by strict inequality of that expression with B_q+1:
|q|p|B_q|
|---:|---:|---:|
|190537|111457|57163|
|111202|65049|33364|
|79335|46408|23804|
|31867|18641|9563|
|15601|9126|4683|
|665|389|201|
|306|179|95|
|53|31|18|
|12|7|6|
|1|—|1|

For 0<=j<190537 put f(0)=0 and f(j)=min_{q<=j}(B_q+f(j-q)). Compute the finite DP using integer arithmetic. Maximum excess numerator 190537 f(j)-57163 j is 11943118 at j62039, less than 63*190537. Thus for n=k*190537+j, the occupancy <=k*57163+f(j). Use its monotone hull B(n)=max(k*57163+max_{i<=j}f(i),(k-1)*57163+max_{i<190537}f(i) if k>=1). Then B(n)<=57163n/190537+63. There are at most n one-arc names and n^3 two-arc endpoint names, so total supports <=3 n^3 2^B(n). The exact anchored A(n,.30) can be used when n<=300. Baseline windows of length L+2 have at most L+3 mechanical patterns; the initial clamp and terminal marks are avoided. Define
 Q(L)=(L+3) min(A(n,.30),3 n^3 2^B(n)) (n<=300),
 Q(L)=(L+3)3 n^3 2^B(n) otherwise.
Q is nondecreasing. In particular log2 Q(L)<.189307 L+4 log2(L+3)+66. The slope comes from .631*57163/190537=.189306292216..., whose product with 5.27 is <.997645.

## Early exact ladders (integer endpoints)

For r in [A,R], first convergent denominator q>2R, Lmax=bitlength(2Rq+1)+7; test P+Lmax+12<A where P=(Lmax+3)A(n,.30) (an upper bound for Q). All comparisons exact.
|A|R|Lmax|P|q|
|---:|---:|---:|---:|---:|
|36000000000|68674959673|81|33799471188|137528045312|
|68674959673|137349919346|85|62601166936|753110839881|
|137349919346|274699838692|86|82295079001|753110839881|
|274699838692|549399677384|90|186996031581|5409303924479|
|549399677384|1098799354768|91|189006741598|5409303924479|
|1098799354768|2197598709536|92|255648727135|5409303924479|
|2197598709536|4395197419072|94|337610309729|11571718688839|
|4395197419072|8790394838144|97|560529408100|52449289519716|
|8790394838144|17580789676288|98|702740430949|52449289519716|
|17580789676288|35161579352576|102|1301084897385|431166034846567|
|35161579352576|70323158705152|103|1712723591274|431166034846567|
|70323158705152|140646317410304|104|1728881361003|431166034846567|
|140646317410304|281292634820608|109|4964797644912|5750934602875680|
|281292634820608|562585269641216|110|5009126195313|5750934602875680|
|562585269641216|1000000000000000|111|6682693337202|5750934602875680|

For x in [A,R], Lmax=bitlength(R+1)+7; first q>2P, test 2Pq<A.
|A|R|Lmax|P|q|
|---:|---:|---:|---:|---:|
|10000000000000000000000|18889465931478580854782|81|33799471188|137528045312|
|18889465931478580854782|37778931862957161709564|82|45454377045|137528045312|
|37778931862957161709564|75557863725914323419128|83|45989134422|137528045312|
|75557863725914323419128|151115727451828646838256|84|61889790039|137528045312|
|151115727451828646838256|302231454903657293676512|85|62601166936|137528045312|
|302231454903657293676512|604462909807314587353024|86|82295079001|753110839881|
|604462909807314587353024|1208925819614629174706048|87|105112535130|753110839881|
|1208925819614629174706048|2417851639229258349412096|88|106280452187|753110839881|
|2417851639229258349412096|4835703278458516698824192|89|143301673052|753110839881|
|4835703278458516698824192|9671406556917033397648384|90|186996031581|753110839881|
|9671406556917033397648384|19342813113834066795296768|91|189006741598|753110839881|
|19342813113834066795296768|38685626227668133590593536|92|255648727135|753110839881|
|38685626227668133590593536|77371252455336267181187072|93|258339766368|753110839881|
|77371252455336267181187072|154742504910672534362374144|94|337610309729|753110839881|
|154742504910672534362374144|309485009821345068724748288|95|431141093474|5409303924479|
|309485009821345068724748288|618970019642690137449496576|96|435540492387|5409303924479|
|618970019642690137449496576|1000000000000000000000000000|97|560529408100|5409303924479|

## Later independent CF ladders

190,000-bit outward log intervals, simultaneous Euclidean expansion: 55,528 common convergents, last denominator 94,988 bits. Stream denominator threshold requests, without maintaining a huge convergent array. For r bands use R=10^E, first q>2R, Lmax=bitlength(2Rq+1)+7 and P=Q(Lmax). Check P+Lmax+12<10^D. Bit margin = bitlength(right)-bitlength(left).

|D|E|Lmax|bits P|margin|
|---:|---:|---:|---:|---:|
|15|16|119|45|5|
|16|17|123|46|8|
|17|18|130|48|9|
|18|19|136|49|11|
|19|20|142|50|14|
|20|21|151|52|15|
|21|22|156|53|17|
|22|23|165|55|19|
|23|24|170|57|20|
|24|25|179|59|21|
|25|26|183|59|25|
|26|27|189|61|26|
|27|28|196|62|28|
|28|29|203|64|30|
|29|30|209|65|32|
|30|45|309|87|13|
|45|67|456|116|34|
|67|100|676|180|43|
|100|150|1006|248|85|
|150|225|1507|350|149|
|225|337|2250|488|260|
|337|505|3365|703|417|
|505|757|5041|1030|648|
|757|1135|7552|1506|1009|
|1135|1702|11320|2232|1539|
|1702|2553|16972|3303|2351|
|2553|3829|25450|4902|3579|
|3829|5743|38165|7328|5392|
|5743|8614|57242|10927|8151|
|8614|12921|85858|16351|12265|
|12921|19381|128775|24476|18447|
|19381|25000|166106|31560|32823|

For x bands Lmax=bitlength(10^E+1)+7, first q>2P with P=Q(Lmax); exact check 2Pq<10^D.
|D|E|Lmax|bits P|margin|
|---:|---:|---:|---:|---:|
|27|28|101|40|6|
|28|29|104|41|10|
|29|30|107|42|12|
|30|31|110|43|13|
|31|32|114|44|13|
|32|33|117|45|16|
|33|34|120|45|18|
|34|35|124|46|17|
|35|36|127|47|21|
|36|37|130|48|23|
|37|38|134|48|25|
|38|39|137|49|25|
|39|40|140|50|27|
|40|60|207|65|2|
|60|90|306|86|26|
|90|135|456|116|62|
|135|202|679|182|82|
|202|303|1014|249|172|
|303|454|1516|350|304|
|454|681|2270|494|519|
|681|1021|3399|715|831|
|1021|1531|5093|1043|1303|
|1531|2296|7635|1524|2037|
|2296|3444|11448|2254|3118|
|3444|5166|17169|3349|4740|
|5166|7749|25749|4955|7247|
|7749|11623|38618|7406|10928|
|11623|17434|57922|11051|16505|
|17434|26151|86879|16546|24822|
|26151|39226|130313|24765|37338|
|39226|58839|195466|37117|56069|
|58839|88258|293194|55622|84213|
|88258|110000|365420|69289|154605|

All 66 later comparisons and 32 early comparisons pass. For tail r>=10^25000, s=log2 r>80000, failure x<2^70 r^5.27 by [effective Padé](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28), so L=ceil(log2(64(x+1)))<=78+5.27s. The displayed bound gives log2 Q<s-10 by evaluating at s80000 (margin >32 before the 10) and derivative comparison. For x>=10^110000, y=log2 x>350000, L<=y+8, 65+5.27 log2 Q<y (margin >14 at y350000, strictly increasing). Thus every failure has Q+L+12<r, Q+6<x, and no actual period <=Q positive cycle with minimum>=x, by the Padé cycle-minimum bound or the x ladder. The early ranges already deal with smaller heights.

## Literal-state collision

The ordered affine carry gives x<=T^t(x)<16(x+t) for t<k; indeed the pre-crossing coefficient slopes are nonnegative and <4, h_j=beta*j-i_j in [0,3). Period-one cycles are impossible. Among Q(L)+1 windows beginning at t=6,...,Q(L)+6, two length-L parity factors coincide before physical time r, avoiding initial clamp and terminal marks. Their starting states lie below 32x<2^L. Equal length-L parity factors determine the same seed residue modulo 2^L; these two states are equal ordinary positive integers. Their cycle lies before the crossing, so its minimum>=x, contradiction. This completes the theorem.

## Exact finite replay (JavaScript)

The width comparison uses an outward-inflated fixed integer threshold, all residues are BigInt. In the following specific requests 2^bitlength(X)<M and the number of high buckets is at least two, so querying the two cyclic consecutive bucket keys is exact. Direct test checks every positive accepted seed, not just the minimum or a sampled orbit.

```js
const thresholdJoin=(m,width,Xstr)=>{const X=BigInt(Xstr),S=1n<<128n,F=2**32,FB=BigInt(F),W=width*F+4;
function log(d){let z=0n,p=BigInt(d);for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return [z,z+161n]}
let [l2,h2]=log(3),[l3,h3]=log(2),b0=[],ph=[];for(let j=0;j<m;j++){let J=BigInt(j)*FB,lo=J*l3/h2,hi=J*h3/l2;if(lo!==hi)throw Error("ambiguous");b0.push(Number(lo/FB));ph.push(Number(lo%FB))}
let L=b0[m-1]-1,M=1n<<BigInt(L),mask=M-1n,h=Math.floor(m/2);if(X>=M)throw Error("threshold too large");
let inv=(M*2n+1n)/3n;if((3n*inv&mask)!==1n)inv=(M+1n)/3n;if((3n*inv&mask)!==1n)throw Error("inv");
let w=[],p=inv;for(let j=0;j<m;j++){w.push(p);p=p*inv&mask}
let shift=BigInt(X.toString(2).length),nb=Number(M>>shift);if(nb>2**52)throw Error("unsafe bucket");let order=Array.from({length:m-1},(_,i)=>i+1).sort((a,b)=>ph[a]-ph[b]);let b=b0.slice(),left=0,right=0,tests=0,passes=0,fail=0,min=M,witness=null;let maxR=0,maxL=0;let seeds=new Set(),descentBad=[],maxSteps=0;function descent(x){let n=x,A=1n,D=1n,k=0;while(k<100000){if(n&1n){A*=3n;n=(3n*n+1n)>>1n}else n>>=1n;D<<=1n;k++;if(D>A){maxSteps=Math.max(maxSteps,k);return n<x}}return false}
function okay(s){if(s.length<3)return true;let g1=0,g2=0,last=s[0],g;for(let i=1;i<=s.length;i++){g=(i===s.length?F+s[0]:s[i])-last;last=s[i];if(g>g1){g2=g1;g1=g}else if(g>g2)g2=g}return F-g1-g2<=W}
for(let cut=-1;cut<order.length;cut++){if(cut>=0){let j=order[cut];b[j]=Math.max(j,b0[j]-1)}
let base=0n,del=[];for(let j=0;j<m;j++){let bit=1n<<BigInt(b[j]);base-=w[j]*bit;del.push((w[j]*(bit>>1n))&mask)}base&=mask;
function enumHalf(start,end,prev0,fn){let s=[];function dfs(j0,prev,z,code){fn(z,code,s);for(let j=j0;j<end;j++){if(b[j]-1<j||b[j]-1<=b[j-1]-(prev===j-1?1:0))continue;let x=ph[j],i=0;while(i<s.length&&s[i]<x)i++;s.splice(i,0,x);if(okay(s))dfs(j+1,j,(z+del[j])&mask,code+2**(j-start));s.splice(i,1)}}dfs(start,prev0,0n,0)}
let bank=new Map(),rr=0,ll=0;
enumHalf(h,m,h-1,(z,code,s)=>{let u=Number(z>>shift),a=bank.get(u);let e=[z,code];if(a)a.push(e);else bank.set(u,[e]);rr++});right+=rr;maxR=Math.max(maxR,rr);
enumHalf(1,h,-2,(z,code,s)=>{ll++;let v=(base+z)&mask,t=(-v)&mask,u=Number(t>>shift);
for(let k of [u,(u+1)%nb]){if(k===u&&k===(u+1)%nb)continue;let a=bank.get(k);if(!a)continue;for(let [z2,c2] of a){tests++;let y=(v+z2)&mask;if(y===0n||y>X)continue;passes++;if((c2%2===1)&&b[h]-b[h-1]===1&&Math.floor(code/2**(h-2))%2===0)continue;
let q=s.slice();for(let j=h;j<m;j++)if(Math.floor(c2/2**(j-h))%2===1)q.push(ph[j]);q.sort((a,b)=>a-b);if(!okay(q))continue;fail++;if(!seeds.has(y)){seeds.add(y);if(!descent(y))descentBad.push(y.toString())}if(y<min){min=y;witness=[cut,code,c2]}}}});left+=ll;maxL=Math.max(maxL,ll)
}
return {m,width,X:X.toString(),L,left,right,maxL,maxR,tests,passes,fail,min:min.toString(),witness,uniqueSeeds:seeds.size,descentBad,maxSteps}
}
console.log(thresholdJoin(64,.30,"10000000000000000000000"))
console.log(thresholdJoin(31,.30,"78336"))
```

The factor-bank A function and outward-log routine are unchanged from the .15 proof. For later ladder reproducibility build requests at the listed exponents, sort by target denominator 2R or 2P, use the simultaneous Euclidean recurrence q_i=a_i q_(i-1)+q_(i-2), and record the first exceeding each request. Initial q_-1=1,q_0=0 in loop convention. Tail coefficients and block capacities are outward.

## Connections and separate routes
[June polygon-apex seam](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L58577-L58584) retains cyclic endpoint gaps; [September mechanical discrepancy](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_guards_20260921_discrepancy.md) retains actual height and arithmetic carry; [boundary entropy](https://github.com/eliottcassidy2000/math/commit/7bd538da9dac0b21c4e3ff0bf2d2f53ab8de1a21) separates naming masks from independent edits. [Three-arc large-height bridge](https://github.com/eliottcassidy2000/each-problem/commit/d3d5fe912b5ba22a3ac426aea9b519140ea7924e) and the independent concurrent one-height-ladder method retain complementary receipts. The next target is more than two floating intervals at ordinary heights, not claiming arbitrary parity words.
