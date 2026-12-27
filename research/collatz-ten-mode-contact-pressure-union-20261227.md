# Ten alternating local repair modes, including reflected zero-contact tariffs, at all physical heights

2026-12-27. The [three-mode theorem](https://github.com/eliottcassidy2000/math/commit/ed63d3370b9aac0dc0df93e7a8737fb8063df2e3) is extended to the union of ten local modes with separate sign contacts. Independent replay certifies the peer-proposed opposite-switch, integer slope and sign-contact modes; the new rational asymmetric contact price adds a genuinely new sufficient region. No new finite seed enumeration is needed.

## Theorem

Use exactly the signed first-coefficient-crossing setting of the linked theorem: shortcut T, beta=log2(3), b_j=max(j,floor(beta*j-a)), 0<=a<=1, i_j=b_j+d_j in increasing order, j<=i_j<=floor(beta*j), d_j in {-1,0,+1}, k=ceil(beta*r). For an actual positive x>1 let L=ceil(log2(64(x+1))), n=ceil(.631(L+2))+1. On any interval of at most n ranks let s count nonzero labels; B_-,B_+ count changes between zero and the corresponding sign in either direction; o counts -1 -> +1; c=B_-+B_++o is the number of changes. The reverse +1 -> -1 is impossible under either mechanical gap. Assume that each interval satisfies **at least one** of the following ten conditions (not necessarily the same condition for different intervals):

1. s<=floor(n/20).
2. c<=floor(n/20).
3. s+log2(5)c<=.07 log2(10)n.
4. s+o+log2(5)c<=.235n.
5. 5c+2s<=floor(.49n).
6. 4c+s<=floor(.35n).
7. s+3B_-+2B_++2o<=floor(.232n).
8. s+3B_++2B_-+2o<=floor(.232n).
9. log2(5/3)s+log2(40)(B_-+o)+2B_+<=.225n.
10. log2(5/3)s+log2(40)(B_++o)+2B_-<=.225n.

Then T^k(x)<x: the exact first coefficient crossing is an actual strict descent. The new rational tariff, e.g. mode 9 at the normalized cost point s/n=.10, B_+/n=.07, B_-/n=o/n=0, is outside all first eight conditions but inside mode 9. This is a comparison of budget regions, not a claim that any chosen budget vector has a positive Collatz realization. No unrestricted Collatz proof.

## A new asymmetric positive transfer

The gap-1 gate is d_next>=d_prev and gap-2 gate forbids only +1->-1. Give each destination nonzero weight 3/5; each -/0 contact or -/+ switch weight 1/40; each +/0 contact weight 1/4. Initial sign receives the same nonzero weight. Scaling by 200, named matrices in sign order -1,0,+1 are

    A1=[[120,5,3],[0,200,30],[0,0,120]],
    A2=[[120,5,3],[3,200,30],[0,50,120]].

For w=(160,2396,1000), independently enumerate every mechanical pattern of every length h=0..128. All satisfy

    A_{g1} ... A_{gh} w <= 519 * 200^h w.

The largest ceiling of row ratios is 519, including h=128. There are 8385 phase cells in the combined replay, including length0. An allowed word has weight >=2^(-.225n). Since sum(w)/min(w)<23, the third-cost count is at most 23*519^ceil((n-1)/128)*2^ceil(45n/200). Physical entropy slope .631*(log2(519)/128+.225)=.1864387636687<1/5.27.

Sign reversal AND time reversal preserve each chronological gate: g+d_next-d_prev is unchanged. The finite mechanical gap language is closed under time reversal (choose a phase in the interior of its cell then reverse the floor differences; endpoints have the adjacent right-hand pattern). Thus the other reflected mode has exactly the same count bound, exchanging B_- and B_+, not o. This is a bijection of mechanical label languages only, not of actual Collatz trajectories.

## Independent receipts for other modes

We replay the previous mode 3 and both marginal modes from the earlier theorem. For modes 4,5,6,7 the weights and checked positive certificates are:

|mode|transition weights in addition to legality|w|scale|ceiling all lengths 0..128|count bound|
|---|---|---|---:|---:|---|
|4| (1/2)^nonzero (1/5)^change (1/2)^opposite |(1405,3383,1000)|20|261|6*261^a*2^ceil(47n/200)|
|5| (71/100)^(2 nonzero+5 change)|(377,1000,271)|100^7|120|ceil(7*120^a*(100/71)^floor(49n/100))|
|6| (61/100)^(nonzero+4 change)|(371,1000,249)|100^5|76|ceil(7*76^a*(100/61)^floor(35n/100))|
|7|2^(-nonzero-3 negative-contact-2 positive-contact-2 opposite)|(302,1000,368)|16|271|5*271^a*2^floor(232n/1000)|

Here a=ceil((n-1)/128). The initial weight is included; mode 7 uses weighted sum (w_-/2+w_0+w_+/2)/min(w)<5 (unweighted sum is not <5). Its reflection has the same bound. Mode 4's scale-20 gap-two matrix adds (0,-)=2 and (+,0)=4; the replay uses precisely these destination weights. The mode 6 source is [public integer tariff proof](https://github.com/eliottcassidy2000/each-problem/commit/8d3b55e46786f8bd3d5349c381d87e8349194d51). All certificates are rederived by the code below; no private chat material is needed.

Separate zero-contact prices cannot be absorbed by telescoping a signed potential. In contrast if u,d count rising and falling changes and Delta is final minus initial sign, u+d=c and u-d=Delta-o: unequal up/down tariffs reduce to a price on o and a bounded endpoint factor. The two zero-contact pair totals are independent extensive coordinates; single-sign excursions witness the distinction. This is the appropriate named transition register rather than charging only total c.

## One compressed finite language for the entire union

Counting every mode separately at small heights would waste the shared language. Define the projected tariff

    log2(5/3)s+2c <= .225n.

Modes 9,10 imply it since log2(40)>2. Modes 3,4 imply it since log2(5/3)<.737 and 2/log2(5)<.862 and their total tariff <=.235n, so the projection <=.203n. Mode 5 implies it because log2(5/3)<.8, giving <=.196n. Mode 6, outside marginal mode 2, has c>floor(n/20), hence c>.05n. Then projection <=log2(5/3)*(.35n-4c)+2c <=[.15log2(5/3)+.10]n<.211n. Modes 7,8 outside marginal mode 1 have s>.05n, and the projection <=.232n-(1-log2(5/3))s<.219n. Thus outside either marginal mode all eight weighted modes fit this one projected language. It is an upper bound only; we DO NOT apply the projected tariff as an unconditional extra mode at large height.

For n<=150 count the projection exactly by mechanical phase, last sign, s,c, using integer comparison

    5^(200s)4^(200c) <= 3^(200s)2^(45n).

At n=29 the count envelope is 127 (prior tariff 83), and at n=39 it is 879. The state budget is safe because s<=.225n/log2(5/3)<.306n, c<=.1125n<.113n. Stream the 150 phase patterns through all shorter lengths and take their monotone envelope. The prior exact marginal counts through n300 are retained. Above n150 use the sum of all eight pressure bounds (including the reflected copies); where the projected bank is available use its minimum with the pressure sum. Consequently Q(L)<=2(n+1)(C(n)+S(n)+J_union(n)) and W=Q+L+12.

At x<=10^9 we have n<=26. In any weighted mode c<=floor(.1125n) (mode 7 itself has c<=.116n, so for n<=26 its bound can be 3 at n=26; however if c=3 and s<=.05n use marginal mode 1; if outside both marginal modes the projection yields c<=floor(.1125n)<=2). More directly every window outside the marginals satisfies the projection itself. Within the marginals, no changes for n<20, at most two for n=20..26. Thus n<9 forces zero changes; n=9..17 allows at most one, and n=18..26 at most two. Cover the first 30 adjacent transitions by at most four overlapping n-windows in the middle range and two in the top range. If r>=31 this gives <=4 changes in the first 31 ranks. The previous exact 504792-configuration prefix, 5 distinct positive seeds <=10^9 all passing at their first coefficient crossing, is literally sufficient. If r<31 the q306 and small seed proof applies. No new seed scan.

## 46 exact height bands and tail

The first decade needs three narrower bands, rather than pretending the earlier single-band margin survives. For each upper endpoint B use Lmax=bitlength(B+1)+7. The lower A strictly exceeds 2W(Lmax)q, with q the first convergent denominator >2W. Independent 70000-bit outward intervals and exact CF comparisons as before.

|A|B|Lmax|bits W|2Wq|
|---:|---:|---:|---:|---:|
|1000000000|2000000000|38|14|820511516|
|2000000000|4000000000|39|14|820575250|
|4000000000|10000000000|41|15|2721666510|

|D (A=10^D)|E (B=10^E)|Lmax|bits W|bit margin|
|---:|---:|---:|---:|---:|
|10|11|44|15|2|
|11|12|47|15|5|
|12|13|51|16|6|
|13|14|54|17|9|
|14|15|57|17|12|
|15|16|61|20|6|
|16|17|64|20|10|
|17|18|67|20|12|
|18|19|71|21|15|
|19|20|74|21|18|
|20|21|77|22|21|
|21|22|81|22|23|
|22|23|84|23|24|
|23|24|87|24|27|
|24|25|91|26|26|
|25|26|94|26|29|
|26|27|97|27|32|
|27|28|101|27|34|
|28|29|104|28|37|
|29|30|107|28|35|
|30|31|110|29|38|
|31|32|114|30|40|
|32|33|117|30|43|
|33|34|120|31|46|
|34|35|124|33|44|
|35|52|180|44|27|
|52|78|267|72|27|
|78|117|396|91|75|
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

All strict. Every mode's separate physical pressure slope is below 1/5.27; the largest bound used is still the earlier variation-only slope .189315. For L>=15000 each individual count is <2^(.189315L+14): for the new contact tariffs this follows from their smaller slopes and bounded ceilings (even the integer tariff mode 6 has slope <.188293). Summing ten bounds, multiply by 2(n+1), add L+12; safely log2 W<.189315L+log2(L+4)+20. At y>=166000, L<=y+8, the effective logarithm criterion y>70+5.27[.189315(y+8)+log2(y+12)+20] holds with margin >108 and increasing. This covers x>=10^50000. The same actual-state repetition proof applies: r>W, Q+1 length-L physical factors before crossing; equal parity factors imply equal integer states below 2^L, excluding a short positive cycle of minimum>=x by the very same convergent or Padé certificate.

## Exact replay

```js
function patterns(N,cb){let S=1n<<128n,F=1n<<32n;function ln(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=2n*S/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}let [l2,h2]=ln(3),[l3,h3]=ln(2);let b=[],p=[];for(let j=0;j<=N;j++){let J=BigInt(j)*F,lo=J*l3/h2,hi=J*h3/l2;if(lo!==hi)throw Error('phase');b.push(Number(lo/F));p.push(Number(lo%F))}if(new Set(p).size!==N+1)throw Error('phase collision');let order=Array.from({length:N},(_,i)=>i+1).sort((i,j)=>p[j]-p[i]);for(let c=-1;c<N;c++){if(c>=0)b[order[c]]++;cb(b)}} 
function cert(){let w=[1405n,3383n,1000n],max=0n,remainders=[];for(let N=0;N<=128;N++){let scale=10n**BigInt(N),hi=0n;patterns(N,b=>{let v=w.slice();for(let j=N;j>=1;j--){let g=b[j]-b[j-1];if(g===1)v=[5n*v[0]+2n*v[1]+v[2],10n*v[1]+v[2],5n*v[2]];else if(g===2)v=[5n*v[0]+2n*v[1]+v[2],v[0]+10n*v[1]+v[2],2n*v[1]+5n*v[2]];else throw Error('gap')}for(let i=0;i<3;i++){let z=(v[i]+scale*w[i]-1n)/(scale*w[i]);if(z>hi)hi=z}});remainders.push(Number(hi));if(hi>max)max=hi}return{max:String(max),last:remainders[128],remainders}}
function projection(N){let KS=Math.floor(.306*N),KC=Math.floor(.113*N),D=KC+1,M=(KS+1)*D,out=Array(N+1).fill(0n),limits=Array.from({length:N+1},(_,n)=>Array.from({length:KS+1},(_,s)=>{let a=5n**BigInt(200*s),b=3n**BigInt(200*s)*2n**BigInt(45*n),q=-1;while(a<=b&&q<KC){q++;a*=4n**200n}return q}));patterns(N-1,b=>{let a=Array.from({length:3},()=>Array(M).fill(0n)),v=Array.from({length:3},()=>Array(M).fill(0n));a[0][D]=1n;a[1][0]=1n;a[2][D]=1n;for(let n=1;n<=N;n++){let sum=0n;for(let s=0;s<=KS;s++)for(let c=0;c<=limits[n][s];c++){let i=s*D+c;sum+=a[0][i]+a[1][i]+a[2][i]}if(sum>out[n])out[n]=sum;if(n===N)break;let g=b[n]-b[n-1];for(let i=0;i<3;i++)v[i].fill(0n);for(let s=0;s<=Math.min(KS,n);s++)for(let c=0;c<=Math.min(KC,n-1);c++){let i=s*D+c;for(let h=0;h<3;h++){let z=a[h][i];if(z===0n)continue;for(let j=0;j<3;j++){let ss=s+(j!==1),cc=c+(h!==j);if(ss<=KS&&cc<=KC&&g+j-h>0)v[j][ss*D+cc]+=z}}}[a,v]=[v,a]}});return out.map(String)}
function asymCert(){let w=[160n,2396n,1000n],max=0n,at=[];for(let N=0;N<=128;N++){let scale=200n**BigInt(N),hi=0n;patterns(N,b=>{let v=w.slice();for(let j=N;j>=1;j--){let g=b[j]-b[j-1];if(g===1)v=[120n*v[0]+5n*v[1]+3n*v[2],200n*v[1]+30n*v[2],120n*v[2]];else v=[120n*v[0]+5n*v[1]+3n*v[2],3n*v[0]+200n*v[1]+30n*v[2],50n*v[1]+120n*v[2]]}for(let i=0;i<3;i++){let z=(v[i]+scale*w[i]-1n)/(scale*w[i]);if(z>hi)hi=z}});if(hi>max)max=hi;at.push(Number(hi))}return{max:String(max),last:at[128]}}

function otherCert(mode){let w=mode==="opp"?[1405n,3383n,1000n]:[377n,1000n,271n],scale=mode==="opp"?20n:100n**7n,max=0n;let M=[null,[],[]];for(let g=1;g<=2;g++)for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++){let k=0n;if(g+b-a>0){if(mode==="opp")k=BigInt(b===0?2:1)*BigInt(a===b?10:a===-1&&b===1?1:2);else{let c=BigInt(5*(a!==b)+2*(b!==0));k=71n**c*100n**(7n-c)}}M[g].push(k)}for(let N=0;N<=128;N++)patterns(N,b=>{let v=w.slice();for(let j=N;j>=1;j--){let A=M[b[j]-b[j-1]];v=Array.from({length:3},(_,i)=>A[3*i]*v[0]+A[3*i+1]*v[1]+A[3*i+2]*v[2])}let sc=scale**BigInt(N);for(let i=0;i<3;i++){let a=(v[i]+sc*w[i]-1n)/(sc*w[i]);if(a>max)max=a}});return String(max)}
function certModes(){let out=[];for(let mode of ["four","split"]){let w=mode==="four"?[371n,1000n,249n]:[302n,1000n,368n],scale=mode==="four"?100n**5n:16n,max=0n;let M=[null,[],[]];for(let g=1;g<=2;g++)for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++){let z=0n;if(g+b-a>0){if(mode==="four"){let k=BigInt(4*(a!==b)+(b!==0));z=61n**k*100n**(5n-k)}else{let k=BigInt((b!==0)+(a!==b?(a===-1&&b!==1||b===-1&&a!==1?3:2):0));z=16n/(2n**k)}}M[g].push(z)}for(let N=0;N<=128;N++)patterns(N,b=>{let v=w.slice();for(let j=N;j>=1;j--){let A=M[b[j]-b[j-1]];v=Array.from({length:3},(_,i)=>A[3*i]*v[0]+A[3*i+1]*v[1]+A[3*i+2]*v[2])}let q=scale**BigInt(N);for(let i=0;i<3;i++){let c=(v[i]+q*w[i]-1n)/(q*w[i]);if(c>max)max=c}});out.push([mode,String(max)])}return out}
const marginal=(N)=>{let S=1n<<128n,F=1n<<32n;function log(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let[l2,h2]=log(3),[l3,h3]=log(2),b=[],phase=[];for(let j=0;j<N;j++){let J=BigInt(j)*F,a=J*l3/h2,h=J*h3/l2;if(a!==h)throw Error("phase");b.push(Number(a/F));phase.push(Number(a%F))}
let order=Array.from({length:N-1},(_,i)=>i+1).sort((a,b)=>phase[b]-phase[a]),K=Math.floor(N/20),C=Array(N+1).fill(0n),S0=Array(N+1).fill(0n);for(let cut=-1;cut<order.length;cut++){if(cut>=0)b[order[cut]]++;let dc=Array.from({length:K+1},()=>[0n,0n,0n]),ds=Array.from({length:K+1},()=>[0n,0n,0n]);dc[0]=[1n,1n,1n];ds[0][1]=1n;ds[1][0]=ds[1][2]=1n;
for(let n=1;n<=N;n++){if(n>1){let gap=b[n-1]-b[n-2],nc=Array.from({length:K+1},()=>[0n,0n,0n]),ns=Array.from({length:K+1},()=>[0n,0n,0n]);for(let k=0;k<=K;k++)for(let i=0;i<3;i++)for(let j=0;j<3;j++){if(gap+j-i<1)continue;let kc=k+(i!==j?1:0),ks=k+(j!==1?1:0);if(kc<=K)nc[kc][j]+=dc[k][i];if(ks<=K)ns[ks][j]+=ds[k][i]}dc=nc;ds=ns}
let c=0n,s=0n;for(let k=0;k<=Math.floor(n/20);k++)for(let i=0;i<3;i++){c+=dc[k][i];s+=ds[k][i]}if(c>C[n])C[n]=c;if(s>S0[n])S0[n]=s}}
let decreases=[];for(let n=2;n<=N;n++)if(C[n]<C[n-1]||S0[n]<S0[n-1])decreases.push(n);for(let n=2;n<=N;n++){if(C[n]<C[n-1])C[n]=C[n-1];if(S0[n]<S0[n-1])S0[n]=S0[n-1]}return{C:C.map(String),S:S0.map(String),decreases}
};
const cf=(bits)=>{const S=1n<<BigInt(bits);function log(d){let D=BigInt(d),w=2n*S/D,z=0n,i=0n;while(w>0n){z+=w/(2n*i+1n);w/=D*D;i++}return [z,z+i+2n]}let [l2,h2]=log(3),[l3,h3]=log(2);let a=l3,b=h2,c=h3,d=l2,p0=0n,p1=1n,q0=1n,q1=0n,qs=[];while(b&&d&&a/b===c/d){let t=a/b;[a,b]=[b,a-t*b];[c,d]=[d,c-t*d];let p=t*p1+p0,q=t*q1+q0;qs.push([p,q]);[p0,p1]=[p1,p];[q0,q1]=[q1,q]}return qs};
console.log(asymCert(),otherCert('opp'),otherCert('five'),certModes());
const raw=projection(150).map(BigInt),P=raw.map((_,i)=>raw.slice(0,i+1).reduce((x,y)=>x>y?x:y,0n));const {C,S}=marginal(300),c=C.map(BigInt),s=S.map(BigInt),qs=cf(70000).map(x=>x[1]),bits=x=>x.toString(2).length,ceil=(a,b)=>(a+b-1n)/b;
function W(L){let n=Math.ceil(631*(L+2)/1000)+1,k=BigInt(Math.floor(n/20)),a=BigInt(Math.ceil((n-1)/128)),b=BigInt(Math.floor((n-1)/128)),pow=200n**k,den=9n**k,cc=ceil(6n*873n**a*pow,den),ss=ceil(4n*774n**b*113n**127n*pow,100n**127n*den),h=BigInt(Math.floor(49*n/100)),f=BigInt(Math.floor(35*n/100)),j=6n*298n**a*10n**BigInt(Math.ceil(7*n/100))+6n*261n**a*2n**BigInt(Math.ceil(47*n/200))+ceil(7n*120n**a*100n**h,71n**h)+ceil(7n*76n**a*100n**f,61n**f)+46n*519n**a*2n**BigInt(Math.ceil(45*n/200))+10n*271n**a*2n**BigInt(Math.floor(232*n/1000));if(n<=150&&P[n]<j)j=P[n];if(n<=300){if(c[n]<cc)cc=c[n];if(s[n]<ss)ss=s[n]}return 2n*BigInt(n+1)*(j+cc+ss)+BigInt(L+12)}
let rows=[];let A=1000000000n;for(let B of [2000000000n,4000000000n,10000000000n]){let L=bits(B+1n)+7,w=W(L),q=qs.find(q=>q>2n*w);if(2n*w*q>=A)throw Error("early");rows.push([String(A),String(B),L,bits(w),String(2n*w*q)]);A=B}let D=10;while(D<50000){let E=Math.min(50000,D<35?D+1:Math.floor(1.5*D)),L=bits(10n**BigInt(E)+1n)+7,w=W(L),q=qs.find(q=>q>2n*w);if(!q||2n*w*q>=10n**BigInt(D))throw Error("band "+D);rows.push([D,E,L,bits(w),bits(10n**BigInt(D))-bits(2n*w*q)]);D=E}console.log(JSON.stringify(rows));
```

## Structural sources and next test

The [joint pressure card](https://github.com/eliottcassidy2000/abstract-structures/commit/48fe23947b492217e3c9b14ba870d311bc597699) distinguishes two costs on the same transition; the [July support-layer archive](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-signed-cancellation-is-support-6-not-t3-opus-S216.md) motivates keeping the joint relationship rather than marginals. A [named wedge after projection](https://github.com/eliottcassidy2000/math/commit/faee76fbf39feb5c92d3d079e826f614501043f2) is a parallel random-model example, not a probabilistic assumption for Collatz. The new projection is an exact finite counting compression, not proof that all actual itineraries satisfy any of the ten modes. The missing task is to force a pressure constraint from the positive integer trajectory itself.
