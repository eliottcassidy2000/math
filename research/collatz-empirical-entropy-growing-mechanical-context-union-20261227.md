# Height-aware empirical information mode and growing mechanical contexts for signed Collatz repairs

2026-12-27. Extend the [ten-mode union](https://github.com/eliottcassidy2000/math/commit/7225bea45d323e9be2b5809145cf6eb9cdac1cf5) by a universal empirical conditional entropy observer, rather than introducing another finite set of pressure tariffs. The entropy rate .30 is close to the effective-log threshold 1/(.631*5.27)=.30075..., and applies already at x>=2^113, including alternating use of the other ten modes. Above x>=2^40000 an additional growing mechanical-context observer is allowed. The theorem covers every height under its height-dependent conditions, not the assertion that actual integer trajectories must satisfy them.

## Theorem

Use the same actual positive first-coefficient-crossing word, signed repair labels d_j and baseline b_j, physical L=ceil(log2(64(x+1))) and rank window n=ceil(.631(L+2))+1 as the linked theorem.

At every height a local n-rank window can satisfy any of the ten previous modes. For x>=2^113 it can alternatively satisfy mode E1:

    h_1 = (1/(n-1)) sum_{g,i} N(g,i) H_2(N(g,i,j)/N(g,i)) <= .30.

Here g is the current baseline gap (1 or 2), i the previous label, j the next label, N are literal observed transition counts, empty rows cost zero. The entropy counts *conditional on the mechanical trace*. Below the specified height this alternative is not claimed. The first n-rank windows used in the state repeat argument are all away from the initial clamp.

For x>=2^40000 it can instead satisfy mode Ep:

    2<=p<=P=floor(L/(1000 log2(L+2))),
    h_p = empirical conditional entropy of the next label
          given previous label and preceding p-1 gaps plus current gap,
    h_p<=.29.

Use actual preceding baseline gaps; p may vary between windows, and the context is used only where those past gaps are available. The old modes retain their original hypotheses on all intervals of <=n ranks. The new modes need only apply at the actual n-rank windows (or equivalently impose them on every such window in the nonclamped region). More precisely, for x>=2^113 assume each relevant n-rank window satisfies at least one old mode's inequalities with the same n, E1 or the eligible Ep. For x<2^113 use the original ten-mode theorem unmodified. Then T^k(x)<x at the first coefficient crossing.

The mechanical context depth may grow on order log(x)/loglog(x) in this theorem, because it conditions on the *known mechanical gap history*, not the unknown preceding p labels. Conditioning on arbitrary preceding label histories costs exponentially many contexts and has a different scale. The decoder sees the gap history first.

## Explicit KT queue bound

For a fixed trace and starting label, use a separate Dirichlet-half predictive queue for each row (g,i). This gives a probability distribution on all legal words: decode the next label using the specified named queue, updating it, and continue. No row counts are transmitted. This is the [Krichevsky--Trofimov method](https://doi.org/10.1109/TIT.1981.1056331), with an explicit finite constant proved here; compare the half-Dirichlet and sequential formula in [Willems, Shtarkov, Tjalkens, Context-tree weighting (1995), Definition 4](https://pure.tue.nl/ws/files/4410667/500524.pdf).

For a row with N observations and d allowed destinations, the ratio of mixture probability to empirical ML likelihood is minimized by putting all counts in a single destination: the sum of functions log Gamma(k+1/2)-k log k is concave in k>=0, since for k>0 its second derivative is psi_1(k+1/2)-1/k<0 by the convex midpoint bound of the integral of (k+t)^-2. Continuity at zero handles empty rows. A concave function on the count simplex has a minimum at a vertex. For d=3 the pure-row ratio is (1/2)_N/(3/2)_N=1/(2N+1). For d=2 the pure ratio is binom(2N,N)/4^N >=1/sqrt(4N+1), by induction (square the successive ratios). d=1 is forced and costs no redundancy.

Gap1 has d=3,2,1 across its sign rows; gap2 has d=3,3,2. Thus there are two binary and three ternary nontrivial queues. Their combined inverse penalty is

    prod_{binary} sqrt(4N+1) prod_{ternary}(2N+1)
    =32 product (N+c)^a
    <= (n+1)^4/16.

Here the two binary shifts c=1/4 and weights a=1/2, three ternary shifts c=1/2 weights a=1; their sums are 2 and 4, and sum of N over these rows <=n-1. Weighted AM--GM gives product (N+c)^a <=(n+1)^4/512. The initial label contributes factor3. Therefore for a fixed mechanical trace the number of words with h1<=.30 is <=(3/16)(n+1)^4*2^(.30(n-1)). Crucially no extra variable-length factor is needed: the physical pigeonhole uses actual n-rank windows, not padded variable-length words. At most n+1 baseline phase cells and two initial offsets give the additional physical factor count

    Q1 <= ceil(3(n+1)^5*2^ceil(.30(n-1))/8).

This uses probability mass rather than a union over all row count tables.

## Mechanical context depth

A length-p factor of an irrational mechanical gap word has at most p+1 patterns: split its starting phase at the p fractional cuts. Every such history has at most three current-label rows, each with at most three legal destinations. Use separately the same KT queues. Each nontrivial row's inverse penalty <=2n+1 (also for binary), so all rows cost <=(2n+1)^(3(p+1)). Given the mechanical trace and initial label, h_p<=.29 therefore gives at most 3(2n+1)^(3(p+1))*2^(.29(n-1)) words. The trace including past p-1 gaps has at most n+p phase cells and two offsets. Sum over p<=P, safely upper bound by

    Qctx <= 6P(n+P+1)(2n+1)^(3(P+1))*2^ceil(.29(n-1)).

This also allows different p from one actual window to another. Phase identification and variable decoder selection are priced, not presumed independent.

## All-height union count and 407 exact bands

Let W10(L) be exactly the old W from the ten-mode certificate. For x>=2^113 take W=W10+Q1; above the contextual cutoff add Qctx+2P. The extra 2P permits starting the repeat bank at physical t=2P+6 instead of t=6; at that point the first relevant expanded baseline rank has enough actual past rank history because b_j<=2j and gaps are at most two. All n-rank windows are actual before r>W: the original j0+n-1<r argument applies with the shifted start. W still counts the union of languages, so the modes can alternate.

For a dyadic band [2^D,2^E], Lmax=E+8 covers all physical L. For context depths use the integer upper bound floor(Lmax/[1000 floor(log2(Lmax+2))]); since L/log2(L+2) is increasing, this is safe simultaneously for all smaller L even at dyadic boundaries. Enable the extra term conservatively whenever Lmax>=40000. All other counts are nondecreasing by the original envelopes.

Independent outward 160000-bit logarithm intervals and streamed common continued fractions verified 407 strict bands. From D=113 to E=500 use one-bit bands, thereafter E=min(320000,floor(1.4D)). Stop at the first denominator serving the final band: 35639 common convergents consumed, final denominator bit length 60668. First row n=80, W=21936954972774770, q=130441933147714940, 2Wq=5722997628046238720033073568127600<2^113=10384593717069655257060992658440192. Minimum bit margin zero; the inequality itself, not the margin approximation, is checked.

|D|E|bits W|bits q|bit margin|
|---:|---:|---:|---:|---:|
|500|700|178|180|141|
|700|979|234|237|229|
|979|1370|310|311|357|
|1370|1917|415|417|538|
|1917|2683|563|568|786|
|2683|3756|769|771|1142|
|3756|5258|1056|1057|1643|
|5258|7361|1456|1457|2344|
|7361|10305|2015|2018|3327|
|10305|14426|2798|2799|4707|
|14426|20196|3892|3893|6640|
|20196|28274|5425|5426|9345|
|28274|39583|7568|7570|13135|
|39583|55416|10568|10570|18445|
|55416|77582|14766|14773|25876|
|77582|108614|20642|20644|36295|
|108614|152059|28869|28871|50874|
|152059|212882|40385|40390|71284|
|212882|298034|56507|56508|99867|
|298034|320000|60666|60668|176699|

The code checks every one-bit band exactly as well. At x<2^113 only the old ten-mode theorem is offered, retaining its seed and all-height proof. There is no claim the empirical test itself closes those smaller heights.

For y=log2 x>=320000, n<=.631L+3.262, P<=L/(1000 log2(L+2)), and 3P log2(2n+1)<=.0032L. Hence log2 Qctx<.1862L+5log2(L+4)+12 by the elementary bounds n<=L+3,P<=L, log2(2n+1)<=log2(L+4)+2 (for the P term use the tighter +1, valid since n<=L+1 for these heights). For Q1 we have log2 Q1<.1893L+5log2(L+4)+2. The old W10 satisfies log2 W10<.189315L+log2(L+4)+20. Combining with the start shift gives safely log2 W<.189315L+5log2(L+4)+23. At y=320000 the effective height comparison y>70+5.27[.189315(y+8)+5log2(y+12)+23] has margin >58 bits and increases thereafter. The actual-state repetition from the prior theorem therefore rules out failure at every claimed height.

## Replay

The prior exact finite projection and pressure banks are included to make the combined ladder independently reproducible. Large convergents are streamed, not stored as a giant table.

```js
function patterns(N,cb){let S=1n<<128n,F=1n<<32n;function ln(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=2n*S/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}let [l2,h2]=ln(3),[l3,h3]=ln(2);let b=[],p=[];for(let j=0;j<=N;j++){let J=BigInt(j)*F,lo=J*l3/h2,hi=J*h3/l2;if(lo!==hi)throw Error('phase');b.push(Number(lo/F));p.push(Number(lo%F))}if(new Set(p).size!==N+1)throw Error('phase collision');let order=Array.from({length:N},(_,i)=>i+1).sort((i,j)=>p[j]-p[i]);for(let c=-1;c<N;c++){if(c>=0)b[order[c]]++;cb(b)}} 
function cert(){let w=[1405n,3383n,1000n],max=0n,remainders=[];for(let N=0;N<=128;N++){let scale=10n**BigInt(N),hi=0n;patterns(N,b=>{let v=w.slice();for(let j=N;j>=1;j--){let g=b[j]-b[j-1];if(g===1)v=[5n*v[0]+2n*v[1]+v[2],10n*v[1]+v[2],5n*v[2]];else if(g===2)v=[5n*v[0]+2n*v[1]+v[2],v[0]+10n*v[1]+v[2],2n*v[1]+5n*v[2]];else throw Error('gap')}for(let i=0;i<3;i++){let z=(v[i]+scale*w[i]-1n)/(scale*w[i]);if(z>hi)hi=z}});remainders.push(Number(hi));if(hi>max)max=hi}return{max:String(max),last:remainders[128],remainders}}
function projection(N){let KS=Math.floor(.306*N),KC=Math.floor(.113*N),D=KC+1,M=(KS+1)*D,out=Array(N+1).fill(0n),limits=Array.from({length:N+1},(_,n)=>Array.from({length:KS+1},(_,s)=>{let a=5n**BigInt(200*s),b=3n**BigInt(200*s)*2n**BigInt(45*n),q=-1;while(a<=b&&q<KC){q++;a*=4n**200n}return q}));patterns(N-1,b=>{let a=Array.from({length:3},()=>Array(M).fill(0n)),v=Array.from({length:3},()=>Array(M).fill(0n));a[0][D]=1n;a[1][0]=1n;a[2][D]=1n;for(let n=1;n<=N;n++){let sum=0n;for(let s=0;s<=KS;s++)for(let c=0;c<=limits[n][s];c++){let i=s*D+c;sum+=a[0][i]+a[1][i]+a[2][i]}if(sum>out[n])out[n]=sum;if(n===N)break;let g=b[n]-b[n-1];for(let i=0;i<3;i++)v[i].fill(0n);for(let s=0;s<=Math.min(KS,n);s++)for(let c=0;c<=Math.min(KC,n-1);c++){let i=s*D+c;for(let h=0;h<3;h++){let z=a[h][i];if(z===0n)continue;for(let j=0;j<3;j++){let ss=s+(j!==1),cc=c+(h!==j);if(ss<=KS&&cc<=KC&&g+j-h>0)v[j][ss*D+cc]+=z}}}[a,v]=[v,a]}});return out.map(String)}

const marginal=(N)=>{let S=1n<<128n,F=1n<<32n;function log(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let[l2,h2]=log(3),[l3,h3]=log(2),b=[],phase=[];for(let j=0;j<N;j++){let J=BigInt(j)*F,a=J*l3/h2,h=J*h3/l2;if(a!==h)throw Error("phase");b.push(Number(a/F));phase.push(Number(a%F))}
let order=Array.from({length:N-1},(_,i)=>i+1).sort((a,b)=>phase[b]-phase[a]),K=Math.floor(N/20),C=Array(N+1).fill(0n),S0=Array(N+1).fill(0n);for(let cut=-1;cut<order.length;cut++){if(cut>=0)b[order[cut]]++;let dc=Array.from({length:K+1},()=>[0n,0n,0n]),ds=Array.from({length:K+1},()=>[0n,0n,0n]);dc[0]=[1n,1n,1n];ds[0][1]=1n;ds[1][0]=ds[1][2]=1n;
for(let n=1;n<=N;n++){if(n>1){let gap=b[n-1]-b[n-2],nc=Array.from({length:K+1},()=>[0n,0n,0n]),ns=Array.from({length:K+1},()=>[0n,0n,0n]);for(let k=0;k<=K;k++)for(let i=0;i<3;i++)for(let j=0;j<3;j++){if(gap+j-i<1)continue;let kc=k+(i!==j?1:0),ks=k+(j!==1?1:0);if(kc<=K)nc[kc][j]+=dc[k][i];if(ks<=K)ns[ks][j]+=ds[k][i]}dc=nc;ds=ns}
let c=0n,s=0n;for(let k=0;k<=Math.floor(n/20);k++)for(let i=0;i<3;i++){c+=dc[k][i];s+=ds[k][i]}if(c>C[n])C[n]=c;if(s>S0[n])S0[n]=s}}
let decreases=[];for(let n=2;n<=N;n++)if(C[n]<C[n-1]||S0[n]<S0[n-1])decreases.push(n);for(let n=2;n<=N;n++){if(C[n]<C[n-1])C[n]=C[n-1];if(S0[n]<S0[n-1])S0[n]=S0[n-1]}return{C:C.map(String),S:S0.map(String),decreases}
};
const raw=projection(150).map(BigInt),P=raw.map((_,i)=>raw.slice(0,i+1).reduce((x,y)=>x>y?x:y,0n));const {C,S}=marginal(300),c=C.map(BigInt),s=S.map(BigInt),bits=x=>x.toString(2).length,ceil=(a,b)=>(a+b-1n)/b;
function W(L){let n=Math.ceil(631*(L+2)/1000)+1,k=BigInt(Math.floor(n/20)),a=BigInt(Math.ceil((n-1)/128)),b=BigInt(Math.floor((n-1)/128)),pow=200n**k,den=9n**k,cc=ceil(6n*873n**a*pow,den),ss=ceil(4n*774n**b*113n**127n*pow,100n**127n*den),h=BigInt(Math.floor(49*n/100)),f=BigInt(Math.floor(35*n/100)),j=6n*298n**a*10n**BigInt(Math.ceil(7*n/100))+6n*261n**a*2n**BigInt(Math.ceil(47*n/200))+ceil(7n*120n**a*100n**h,71n**h)+ceil(7n*76n**a*100n**f,61n**f)+46n*519n**a*2n**BigInt(Math.ceil(45*n/200))+10n*271n**a*2n**BigInt(Math.floor(232*n/1000));if(n<=150&&P[n]<j)j=P[n];if(n<=300){if(c[n]<cc)cc=c[n];if(s[n]<ss)ss=s[n]}return 2n*BigInt(n+1)*(j+cc+ss)+BigInt(L+12)}

function Wnew(L){let n=Math.ceil(631*(L+2)/1000)+1;let P=L>=40000?Math.floor(L/(1000*(bits(BigInt(L+2))-1))):0,extra=P>=2?6n*BigInt(P)*BigInt(n+P+1)*BigInt(2*n+1)**BigInt(3*(P+1))*2n**BigInt(Math.ceil(29*(n-1)/100)):0n;return W(L)+ceil(3n*BigInt(n+1)**5n*2n**BigInt(Math.ceil(30*(n-1)/100)),8n)+extra+2n*BigInt(P)}
let req=[],D=113;while(D<320000){let E=Math.min(320000,D<500?D+1:Math.floor(D*1.4)),L=E+8,w=Wnew(L);req.push({D,E,L,w});D=E}
const bitsN=160000,S0=1n<<BigInt(bitsN);function logF(d){let D=BigInt(d),w=2n*S0/D,z=0n,i=0n;while(w>0n){z+=w/(2n*i+1n);w/=D*D;i++}return[z,z+i+2n]}let[l2,h2]=logF(3),[l3,h3]=logF(2),a=l3,b=h2,c0=h3,d=l2,q0=1n,q1=0n,idx=0,count=0,last=0,rows=[];while(b&&d&&a/b===c0/d){let t=a/b;[a,b]=[b,a-t*b];[c0,d]=[d,c0-t*d];let q=t*q1+q0;[q0,q1]=[q1,q];count++;last=bits(q);while(idx<req.length&&q>2n*req[idx].w){let {D,E,L,w}=req[idx++],v=2n*w*q,ok=v<2n**BigInt(D);rows.push([D,E,bits(w),bits(q),D-bits(v),ok]);if(!ok)throw Error("fail "+D)}if(idx===req.length)break}if(idx!==req.length)throw Error("incomplete "+idx);
console.log({len:rows.length,first:rows[0],lastRow:rows.at(-1),minMargin:Math.min(...rows.map(r=>r[4])),count,last,late:rows.filter(r=>r[0]>=500)})
```

## Scope and remaining barrier

The [adaptive unit information archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_adaptive_unit_information_erdos_20261210.md) separates information about a named read from the work of transmitting its answer; the [transition-tariff projection](https://github.com/eliottcassidy2000/abstract-structures/commit/631d4357c6504c97079b41674f71bd5912ac67fb) compresses a fixed finite family, whereas the present queue method avoids transmitting the transition tables entirely. A local window with high first-order entropy may still have low mechanical-history-conditioned entropy. Consequently any counterexample in the signed envelope satisfying the height threshold must evade every eligible mode at some actual window. The genuine unresolved arithmetic step is deriving a useful entropy implication from the positive integer trajectory, not another formal coding construction. No unrestricted Collatz result.
