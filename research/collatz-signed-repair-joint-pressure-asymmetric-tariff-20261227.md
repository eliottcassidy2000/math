# A local joint pressure half-plane for signed Collatz repairs, with alternating empirical modes

2026-12-27. The [geometry-free marginal theorem](https://github.com/eliottcassidy2000/math/commit/77201255067c0c01c93e956d2e57c62fa490b8ab) is enlarged by a third mode, a whole **asymmetric weighted half-plane**, not merely a 7% rectangle. The distinct modes can alternate arbitrarily between local windows.

## Theorem

Use shortcut T, beta=log2(3), integer ranks j=0,...,r-1, b_j=max(j,floor(beta*j-a)), 0<=a<=1, and k=ceil(beta*r). Let i_j=b_j+d_j with d_j in {-1,0,+1}, strictly increasing, j<=i_j<=floor(beta*j), and suppose these are the odd positions of an actual positive seed x>1 up to its first coefficient crossing k. Put L=ceil(log2(64(x+1))), n=ceil(.631(L+2))+1. On each interval of at most n consecutive ranks let s count nonzero d_j and c count adjacent sign-label changes. Require at least one of

* s<=floor(n/20);
* c<=floor(n/20);
* 2^(100s) 5^(100c) <= 10^(7n).

Then T^k(x)<x, hence the first actual strict descent is at k. The third condition is equivalently s+log2(5)c <= .07 log2(10)n. It admits s=c=floor(.07n), or e.g. (s/n,c/n)=(.11,.05), (.09,.06), (.05,.075), or (.02,.09), up to integral rounding. It can be used in some rank windows and the original marginal modes in others. No phase arcs, spacing, or globally fixed repair rule is assumed. This is a restricted Collatz itinerary theorem, not unrestricted Collatz.

## Joint pressure, not product of marginal estimates

The named transition gates away from the clamp are gap1: next label >= previous; gap2: exclude +1 -> -1. Weight each edge by (1/2)^(destination nonzero)*(1/5)^(changed), and give the initial label weight 1/2 if nonzero, otherwise 1. In sign order -1,0,+1, ten times the matrices are

    A1 = [[5,2,1],[0,10,1],[0,0,5]],
    A2 = [[5,2,1],[1,10,1],[0,2,5]].

Literal weighted word mass is 2^(-s)5^(-c). The third mode assigns each allowed word mass >=10^(-.07n). For w=(1405,3383,1000), for every 128-gap mechanical phase pattern,

    A_{g1} ... A_{g128} w <= 298*10^128 w.

The same inequality with length r and RHS 298*10^r w holds for ALL shorter mechanical patterns (0<=r<=128), by exactly enumerating phase cells at each length. This checks the remainder directly; these matrices do not dominate identity. The maximum ceiling of row ratios for every length is 298, attained at 128. The exact replay below uses independent outward 128-bit logarithm intervals and checks all phase cuts distinct. Since sum(w)/min(w)<6, the count in mode three is at most

    J(n)=6*298^ceil((n-1)/128)*10^ceil(7n/100).

Its asymptotic physical bit slope is .631*(log2(298)/128+.07*log2(10))=.1872474962668906 <1/5.27. The ceiling in the tariff is essential: the constraint is on the weighted sum and not necessarily either integral marginal. This is a joint transfer, analogous to the distinction between named support cancellation and absolute marginal estimates in the [July support-layer archive](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-signed-cancellation-is-support-6-not-t3-opus-S216.md). The latter is a structural analogy, not a deduction of the former. The classical parity-cylinder identity is in [Lagarias, The 3x+1 Problem and its Generalizations, Theorems B and C](https://web.williams.edu/Mathematics/sjmiller/public_html/310Fa25/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf).

## Union factor bank and exact small seeds

Use the prior marginal bounds C(n),S(n), plus J(n) above. For n<=200 the two-budget exact DP tracks s,c,last sign, using every length-199 mechanical pattern, and extracts at each prefix the entries satisfying the literal integer tariff. All shorter patterns extend to a length-199 pattern. Maxima need not be monotone, so take their monotone envelope; e.g. envelope J(29)=83, J(39)=402. For the marginal counts retain the prior exact n<=300 envelope and their coarse pressure bounds. The combined factor bound is Q(L)=2(n+1)(C(n)+S(n)+J(n)), with the minimum of the exact bank envelope and pressure bound while available. Counting both types of phase and start offset is as in the prior theorem. The union is of languages, not an independence claim. W=Q+L+12.

For x<=10^9, L<=37 and n<=26. In the new tariff mode c <= floor(.07 log(10)/log(5)*n), less than 1 for n<10, <=1 for 10<=n<=19, <=2 for 20<=n<=26. Marginal modes have the same change cap in these ranges (a single nonzero creates at most two changes). Thus if r>=31, the first 30 transitions can be covered by at most four overlapping n-rank windows for n=10..19 and two for n=20..26, giving at most four changes total. For n<10 all labels are constant, starting at zero. The existing exact m31 signed prefix replay with <=4 changes gives 504792 legal configurations and 5 distinct seeds <=10^9, all descending at the first coefficient crossing. If r<31, the earlier convergent q306 implies x<78336 under failure, independently replayed. This is literally the same finite bank as the earlier theorem, not a fresh unverified scan.

## One-height ladder and unconditional high tail

Under failure the earlier positive coefficient Padé and convergent lemmas imply r>W and no positive cycle of period<=Q with minimum>=x whenever 2Wq<x for first convergent q>2W, or 2^70 W^5.27<x. See the [effective logarithm certificate](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28). For each band [10^D,10^E] below, use Lmax=bitlength(10^E+1)+7 and W(Lmax), nondecreasing by the envelopes and coarse bounds. Independent 70000-bit outward logarithm intervals yield 20530 common convergents, final q of 34989 bits. All comparisons strict; first 2Wq=924971542<10^9.

|D|E|Lmax|bits W|bit margin|
|---:|---:|---:|---:|---:|
|9|10|41|14|0|
|10|11|44|14|2|
|11|12|47|15|5|
|12|13|51|15|8|
|13|14|54|15|11|
|14|15|57|16|13|
|15|16|61|19|6|
|16|17|64|20|10|
|17|18|67|20|13|
|18|19|71|20|15|
|19|20|74|21|19|
|20|21|77|21|22|
|21|22|81|21|24|
|22|23|84|22|28|
|23|24|87|22|31|
|24|25|91|26|26|
|25|26|94|26|30|
|26|27|97|26|33|
|27|28|101|26|35|
|28|29|104|27|39|
|29|30|107|27|42|
|30|31|110|27|44|
|31|32|114|28|46|
|32|33|117|28|50|
|33|34|120|28|48|
|34|35|124|32|48|
|35|52|180|40|34|
|52|78|267|57|57|
|78|117|396|88|80|
|117|175|589|134|117|
|175|262|878|194|192|
|262|393|1313|277|316|
|393|589|1964|400|505|
|589|883|2941|583|789|
|883|1324|4406|861|1208|
|1324|1986|6605|1276|1846|
|1986|2979|9904|1895|2806|
|2979|4468|14850|2835|4224|
|4468|6702|22271|4233|6374|
|6702|10053|33403|6346|9570|
|10053|15079|50099|9501|14391|
|15079|22618|75143|14247|21595|
|22618|33927|112711|21362|32407|
|33927|50000|166104|31466|49771|

For L>=15000 the earlier log2 C<.189315L+14 and log2 S<.188459L+26 imply both <.189315L+14. The joint bound gives log2 J<.1873L+16 (using n<=.631L+3.262, log2 298<8.22, log2 10<3.322), also <.189315L+14. Therefore log2 W<.189315L+log2(L+4)+18. At y=log2 x>=166000, with L<=y+8, y-70-5.27[.189315(y+8)+log2(y+12)+18]>119 and increasing. This covers x>=10^50000.

In the failed first crossing, the actual states at t=6,...,Q+6 remain in [x,32x) subset [x,2^L); the count of actual L-bit factors is at most Q, because actual n-rank windows exist before r>Q+L+12, away from initial clamp. Equal parity words give equal residues mod2^L, hence equal integer states (not just a symbolic loop). The positive cycle thereby created has minimum>=x, impossible by the same height bound. This closes every height.

## Reproduction (JavaScript, exact integer arithmetic in all pressure and factor certificates)

```js
function patterns(N,cb){let S=1n<<128n,F=1n<<32n;function ln(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=2n*S/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}let [l2,h2]=ln(3),[l3,h3]=ln(2);let b=[],p=[];for(let j=0;j<=N;j++){let J=BigInt(j)*F,lo=J*l3/h2,hi=J*h3/l2;if(lo!==hi)throw Error('phase');b.push(Number(lo/F));p.push(Number(lo%F))}if(new Set(p).size!==N+1)throw Error('phase collision');let order=Array.from({length:N},(_,i)=>i+1).sort((i,j)=>p[j]-p[i]);for(let c=-1;c<N;c++){if(c>=0)b[order[c]]++;cb(b)}} 
function cert(){let w=[1405n,3383n,1000n],max=0n,remainders=[];for(let N=0;N<=128;N++){let scale=10n**BigInt(N),hi=0n;patterns(N,b=>{let v=w.slice();for(let j=N;j>=1;j--){let g=b[j]-b[j-1];if(g===1)v=[5n*v[0]+2n*v[1]+v[2],10n*v[1]+v[2],5n*v[2]];else if(g===2)v=[5n*v[0]+2n*v[1]+v[2],v[0]+10n*v[1]+v[2],2n*v[1]+5n*v[2]];else throw Error('gap')}for(let i=0;i<3;i++){let z=(v[i]+scale*w[i]-1n)/(scale*w[i]);if(z>hi)hi=z}});remainders.push(Number(hi));if(hi>max)max=hi}return{max:String(max),last:remainders[128],remainders}}
function tariff(N){let KS=Math.floor(.233*N),KC=Math.floor(.101*N),D=KC+1,M=(KS+1)*D,out=Array(N+1).fill(0n),limits=Array.from({length:N+1},(_,n)=>Array.from({length:KS+1},(_,s)=>{let a=2n**BigInt(100*s),b=10n**BigInt(7*n),q=-1;while(a<=b&&q<KC){q++;a*=5n**100n}return q}));patterns(N-1,b=>{let a=Array.from({length:3},()=>Array(M).fill(0n)),v=Array.from({length:3},()=>Array(M).fill(0n));a[0][D]=1n;a[1][0]=1n;a[2][D]=1n;for(let n=1;n<=N;n++){let sum=0n;for(let s=0;s<=KS;s++)for(let c=0;c<=limits[n][s];c++){let i=s*D+c;sum+=a[0][i]+a[1][i]+a[2][i]}if(sum>out[n])out[n]=sum;if(n===N)break;let g=b[n]-b[n-1];for(let i=0;i<3;i++)v[i].fill(0n);for(let s=0;s<=Math.min(KS,n);s++)for(let c=0;c<=Math.min(KC,n-1);c++){let i=s*D+c;for(let h=0;h<3;h++){let z=a[h][i];if(z===0n)continue;for(let j=0;j<3;j++){let ss=s+(j!==1),cc=c+(h!==j);if(ss<=KS&&cc<=KC&&g+j-h>0)v[j][ss*D+cc]+=z}}}[a,v]=[v,a]}});return out.map(String)}

const marginal=(N)=>{let S=1n<<128n,F=1n<<32n;function log(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let[l2,h2]=log(3),[l3,h3]=log(2),b=[],phase=[];for(let j=0;j<N;j++){let J=BigInt(j)*F,a=J*l3/h2,h=J*h3/l2;if(a!==h)throw Error("phase");b.push(Number(a/F));phase.push(Number(a%F))}
let order=Array.from({length:N-1},(_,i)=>i+1).sort((a,b)=>phase[b]-phase[a]),K=Math.floor(N/20),C=Array(N+1).fill(0n),S0=Array(N+1).fill(0n);for(let cut=-1;cut<order.length;cut++){if(cut>=0)b[order[cut]]++;let dc=Array.from({length:K+1},()=>[0n,0n,0n]),ds=Array.from({length:K+1},()=>[0n,0n,0n]);dc[0]=[1n,1n,1n];ds[0][1]=1n;ds[1][0]=ds[1][2]=1n;
for(let n=1;n<=N;n++){if(n>1){let gap=b[n-1]-b[n-2],nc=Array.from({length:K+1},()=>[0n,0n,0n]),ns=Array.from({length:K+1},()=>[0n,0n,0n]);for(let k=0;k<=K;k++)for(let i=0;i<3;i++)for(let j=0;j<3;j++){if(gap+j-i<1)continue;let kc=k+(i!==j?1:0),ks=k+(j!==1?1:0);if(kc<=K)nc[kc][j]+=dc[k][i];if(ks<=K)ns[ks][j]+=ds[k][i]}dc=nc;ds=ns}
let c=0n,s=0n;for(let k=0;k<=Math.floor(n/20);k++)for(let i=0;i<3;i++){c+=dc[k][i];s+=ds[k][i]}if(c>C[n])C[n]=c;if(s>S0[n])S0[n]=s}}
let decreases=[];for(let n=2;n<=N;n++)if(C[n]<C[n-1]||S0[n]<S0[n-1])decreases.push(n);for(let n=2;n<=N;n++){if(C[n]<C[n-1])C[n]=C[n-1];if(S0[n]<S0[n-1])S0[n]=S0[n-1]}return{C:C.map(String),S:S0.map(String),decreases}
};
const cf=(bits)=>{const S=1n<<BigInt(bits);function log(d){let D=BigInt(d),w=2n*S/D,z=0n,i=0n;while(w>0n){z+=w/(2n*i+1n);w/=D*D;i++}return [z,z+i+2n]}let [l2,h2]=log(3),[l3,h3]=log(2);let a=l3,b=h2,c=h3,d=l2,p0=0n,p1=1n,q0=1n,q1=0n,qs=[];while(b&&d&&a/b===c/d){let t=a/b;[a,b]=[b,a-t*b];[c,d]=[d,c-t*d];let p=t*p1+p0,q=t*q1+q0;qs.push([p,q]);[p0,p1]=[p1,p];[q0,q1]=[q1,q]}return qs};
console.log(cert());
const raw=tariff(200).map(BigInt), J=raw.map((_,i)=>raw.slice(0,i+1).reduce((x,y)=>x>y?x:y,0n));
const {C,S}=marginal(300), c=C.map(BigInt),s=S.map(BigInt);
function W(L){let n=Math.ceil(631*(L+2)/1000)+1,K=Math.ceil(7*n/100),j=6n*298n**BigInt(Math.ceil((n-1)/128))*10n**BigInt(K),k=BigInt(Math.floor(n/20)),pow=200n**k,den=9n**k,cc=(6n*873n**BigInt(Math.ceil((n-1)/128))*pow+den-1n)/den,ss=(4n*774n**BigInt(Math.floor((n-1)/128))*113n**127n*pow+100n**127n*den-1n)/(100n**127n*den);if(n<=200&&J[n]<j)j=J[n];if(n<=300){if(c[n]<cc)cc=c[n];if(s[n]<ss)ss=s[n]}return 2n*BigInt(n+1)*(j+cc+ss)+BigInt(L+12)}
const qs=cf(70000).map(x=>x[1]), bits=x=>x.toString(2).length;let D=9;while(D<50000){let E=Math.min(50000,D<35?D+1:Math.floor(1.5*D)),L=bits(10n**BigInt(E)+1n)+7,w=W(L),q=qs.find(q=>q>2n*w);if(!q||2n*w*q>=10n**BigInt(D))throw Error('height band '+D);console.log(D,E,L,bits(w),bits(10n**BigInt(D))-bits(2n*w*q));D=E}

```

## Remaining question

The new half-plane is one exposed sufficient region of the bivariate pressure. Other positive rational transition weights can expose further regions. It remains to prove that all actual near-critical trajectories fit any such region; this work does not assert that fact.
