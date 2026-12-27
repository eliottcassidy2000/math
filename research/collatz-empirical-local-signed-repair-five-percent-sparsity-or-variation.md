# Empirical local signed-repair theorem: either sparsity or variation, 5% each, no phase geometry

2026-12-27. This extends the [fixed-word three-arc language theorem](https://github.com/eliottcassidy2000/math/commit/9b789b61e4b2e2f1d14f8d5644ce39afba852602), but makes NO assumption on arc locations, component count, phase rule or spacing of actual repairs.

Let beta=log_2 3, b_j=max(j,floor(beta*j-a)), 0<=a<=1, r>=1, k=ceil(beta*r). Choose signed repair labels d_j in {-1,0,+1}, i_j=b_j+d_j, final positions strictly increasing with j<=i_j<=floor(beta*j). For any positive realization x, put L=ceil(log_2(64(x+1))), n=ceil(.631(L+2))+1 and K=floor(n/20). Assume every interval of at most n consecutive ranks satisfies **at least one** of
- at most K nonzero repair labels (local sparsity), or
- at most K changes between consecutive repair labels (local variation).
The alternative may differ between windows. Then **actual first strict descent occurs at k**, except seed1,r1. In particular the repairs may be dense and need not fit any specified phase components. This is still a restricted critical-coefficient itinerary, not general Collatz.

## Physical window count and the legal transition gates

Away from the initial clamp, b_(j+1)-b_j is 1 or 2. Since i_(j+1)>i_j, a gap1 requires d_(j+1)>=d_j; a gap2 excludes only +1 -> -1. Index the three labels -1,0,+1. For a local n-rank label word define two counts of changes or nonzero labels <=K, respecting only the stated chronological transition gates (ignoring any further endpoint restrictions is safe for upper bounds).

An expanded physical factor of L+2 sites is determined by the phase u of its first mechanical rank and offset d in {0,1}. Relative positions are floor(beta*h+u). At most n intervals in u give distinct n-rank gap patterns; floor is right-continuous. So at most 2(n+1) possible baseline-offset patterns, with n consecutive labels. A possible concern is extending a physically shorter factor to n ranks: in the repeat argument t<=Q+6, r>Q+L+12; the first baseline rank j0<=b_j0<=t and n<=L+3 imply j0+n-1<r. Thus use the actual n-rank window, not a fictitious signed extension; it satisfies the empirical alternative. The relevant parity factor is a restriction of those labels. Consequently Q(L)<=2(n+1)(C(n)+S(n)), where C,S are maximal legal signed-label counts for the two modes over every n-rank mechanical gap pattern. Even a mixture of modes from one window to the next is covered.

## Exact weighted 128-gap certificates

Set z=9/200. For weighted changes use
  M1=[[1,z,z],[0,1,z],[0,0,1]],
  M2=[[1,z,z],[z,1,z],[0,z,1]].
Equal labels have weight1; changes weight z; start vector all ones.
For weighted sparse labels use
  N1=[[z,1,z],[0,1,z],[0,0,z]],
  N2=[[z,1,z],[z,1,z],[0,1,z]];
the destination contributes z iff it is nonzero; initial weights [z,1,z].

Every 128-gap mechanical factor is one of 129 patterns obtained by rotating its phase through sorted fractional cuts, exactly by outward 128-bit ln2,ln3 intervals. Scale each matrix by 200, and for every pattern multiply its integer matrices into the indicated positive column vector from the right (reverse chronological application). The verified componentwise inequalities are
  (product M) w_C <= 873 w_C,  w_C=(2539,2061,1000);
  (product N) w_S <= 774 w_S,  w_S=(1131,1084,1000).
These are exact integer inequalities after multiplying the right side by 200^128. Maximum ceiling of row ratio over 129 patterns is 873 (change), 774 (sparse). For reproducibility the following code sweeps precisely those patterns:

```js
const Sc=1n<<128n,Fc=1n<<32n;function ln(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=2n*Sc/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let[l2,h2]=ln(3),[l3,h3]=ln(2);function check(mode){let d=128,b=[],phase=[];for(let j=0;j<=d;j++){let J=BigInt(j)*Fc,lo=J*l3/h2,hi=J*h3/l2;if(lo!==hi)throw Error("phase");b.push(Number(lo/Fc));phase.push(Number(lo%Fc))}
let order=Array.from({length:d},(_,i)=>i+1).sort((i,j)=>phase[j]-phase[i]),w=mode==="c"?[2539n,2061n,1000n]:[1131n,1084n,1000n],scale=200n**128n,max=0n;for(let c=-1;c<order.length;c++){if(c>=0)b[order[c]]++;let v=w.slice();for(let j=d;j>=1;j--){let gap=b[j]-b[j-1];if(mode==="c"){if(gap===1)v=[200n*v[0]+9n*(v[1]+v[2]),200n*v[1]+9n*v[2],200n*v[2]];else v=[200n*v[0]+9n*(v[1]+v[2]),200n*v[1]+9n*(v[0]+v[2]),200n*v[2]+9n*v[1]]}else{if(gap===1)v=[9n*v[0]+200n*v[1]+9n*v[2],200n*v[1]+9n*v[2],9n*v[2]];else v=[9n*v[0]+200n*v[1]+9n*v[2],9n*v[0]+200n*v[1]+9n*v[2],200n*v[1]+9n*v[2]]}}for(let i=0;i<3;i++){let g=(v[i]+scale*w[i]-1n)/(scale*w[i]);if(g>max)max=g}}return String(max)}
console.log(check("c"),check("s"))
```

For changes, extend any remaining block of <128 gaps to a full mechanical block; since M_i>=I componentwise the partial weighted norm cannot exceed 873. Sum of entries of w_C divided by its minimum is 5.6<6. For sparse count, padding argument is not valid (N_i do not dominate I); instead one-step weighted norm <=113/100, since its maximum exact row ratio is 1.129. Sum of entries of w_S divided by its minimum is 3.215<4; initial vector also <=ones. Since every word of cost <=K contributes at least z^K, the following monotone coarse bounds hold:
 C(n)<=ceil(6*873^ceil((n-1)/128)*(200/9)^K),
 S(n)<=ceil(4*774^floor((n-1)/128)*(113/100)^127*(200/9)^K).
At 5% local cost, the corresponding leading physical slopes are .189314776486... and .188458745680..., both strictly below 1/5.27. Chronological legality is critical: treating every changed sign as two independent choices at density .05 would exceed the threshold.

## Exact finite prefix without phase geometry

For x<=10^9, L<=37 and n<=26. If n<20 then K=0 and every adjacent pair either has no changes or has no edited positions, hence d_j constant with d_0=0. Otherwise K<=1; every window in the union of the two modes has at most two changes (a lone nonzero label can create two boundaries). Cover the 30 adjacent transitions in the first m31 ranks by at most two overlapping allowable windows (n>=20), so at most four changes. Enumerate all 31 cut patterns and legal signed prefix words starting with d_0=0 and <=4 changes. Lower L0=floor(beta*(31-1))-1=46 seed bits are unaffected by subsequent ranks, by earliest possible mark floor(beta*31)-2>=L0. Exact modular residue as in the [signed gap100 proof](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2). 504,792 configurations, 5 distinct residues <=10^9, min 197661927. All five ordinary seeds actually first descend at their coefficient crossings, max53 shortcut steps. If r<31 failure implies x<78336 by q306 and the [independent scan](https://github.com/eliottcassidy2000/math/commit/7946b804ddec5aa900f59b64726a6c479b33b8c2) already checked all 39,167 odd seeds through that height. Thus x>10^9 for any remaining failure. For either mode alone at this cutoff one can use <=2 changes or <=2 nonzero labels; both independent smaller scans have no residues below X, minimum 3477008431.

## Exact small factor bank and 44-band one-height ladder

For n<=300, compute C,S exactly by DP over number of changes or nonzero labels and last sign, for each mechanical gap pattern. For all n at once, enumerate the 300 phase cells at N=300, stream their prefix matrices with budget floor(300/20), and at each shorter n sum coefficients only up to floor(n/20). Every shorter mechanical pattern extends to some N-cell, so this gives the maxima for all n<=300. Their monotone envelopes agree with the maxima at every n in the replay (no decreases; n29 gives C121,S37). This avoids relying on unproved monotonicity of sparse counts. Use the min of these monotone envelopes and coarse bounds through n300, coarse thereafter. Define
 W(L)=2(n+1)(C(n)+S(n))+L+12.
All bounds are nondecreasing including at the transition. For each x-band [10^D,10^E], Lmax=bitlength(10^E+1)+7, W=W(Lmax), choose first convergent q>2W. An exact comparison 2Wq<10^D excludes r<=W under terminal failure and also cycles of period<=Q=W-Lmax-12 whose minimum>=x; the earlier [Padé proof](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) provides the direct tails.
Use 70000-bit outward atanh intervals; simultaneous Euclidean CF 20530 common convergents, last denominator 34989 bits. All rows strict, including the first with zero bit margin: W9533, q31867, 2Wq=607576222<10^9.

|D|E|Lmax|bits W|bit margin|
|---:|---:|---:|---:|---:|
|9|10|41|14|0|
|10|11|44|14|4|
|11|12|47|14|7|
|12|13|51|14|10|
|13|14|54|14|14|
|14|15|57|15|15|
|15|16|61|19|6|
|16|17|64|19|10|
|17|18|67|20|13|
|18|19|71|20|16|
|19|20|74|20|20|
|20|21|77|20|22|
|21|22|81|20|25|
|22|23|84|21|29|
|23|24|87|21|32|
|24|25|91|25|26|
|25|26|94|26|30|
|26|27|97|26|33|
|27|28|101|26|36|
|28|29|104|26|39|
|29|30|107|26|42|
|30|31|110|26|45|
|31|32|114|27|48|
|32|33|117|27|51|
|33|34|120|27|54|
|34|35|124|32|48|
|35|52|180|39|35|
|52|78|267|57|57|
|78|117|396|81|90|
|117|175|589|134|119|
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
|33927|40000|132885|25184|62333|

For large L, log2 C<.189315L+14 and log2 S<.188459L+26. For L>=15000 the latter is less than .189315L+14, hence log2 W<.189315 L+log2(L+4)+17. For x>=10^40000, y=log2 x>132000, L<=y+8, the inequality y>70+5.27[.189315(y+8)+log2(y+12)+17] holds with margin >47 at 132000 and grows thereafter. This forces r>W and excludes all actual positive cycles of period<=Q min>=x.

## Actual repeated state

In the pre-crossing region x<=T^t(x)<16(x+t) by the ordered affine carry, independently of any phase support or spacing. If first crossing fails, the inequalities above imply Q+L+12<r and Q+6<x, hence Q+1 length-L parity windows start at t=6,...,Q+6, before physical time r (and thus before k), avoiding clamp and terminal. All starting states are below 32x<2^L; two equal words give equal residues mod2^L and hence equal ordinary integer states. The resulting positive cycle has minimum>=x, contradicting the height ladder or Padé tail. Period1 is impossible. This proves the theorem.

## Replay source

```js
const prefix=(m,Xstr,maxChanges)=>{let X=BigInt(Xstr),S=1n<<128n,F=1n<<32n;function log(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let[l2,h2]=log(3),[l3,h3]=log(2),b0=[],phase=[];for(let j=0;j<m;j++){let J=BigInt(j)*F,lo=J*l3/h2,hi=J*h3/l2;if(lo!==hi)throw Error("phase");b0.push(Number(lo/F));phase.push(Number(lo%F))}
let L=b0[m-1]-1,M=1n<<BigInt(L),mask=M-1n,inv=(2n*M+1n)/3n;if((3n*inv&mask)!==1n)inv=(M+1n)/3n;let w=[],p=inv;for(let j=0;j<m;j++){w.push(p);p=p*inv&mask}
let order=Array.from({length:m-1},(_,i)=>i+1).sort((a,b)=>phase[a]-phase[b]),b=b0.slice(),total=0,hits=0,unique=new Set(),min=M,maxSteps=0,fail=[];
function descent(x){let n=x,A=1n,D=1n,k=0;while(k<100000){if(n&1n){A*=3n;n=(3n*n+1n)>>1n}else n>>=1n;D<<=1n;k++;if(D>A){maxSteps=Math.max(maxSteps,k);return n<x}}return false}
for(let cut=-1;cut<order.length;cut++){if(cut>=0){let j=order[cut];b[j]=Math.max(j,b0[j]-1)}
function dfs(j,last,prev,changes,z){if(j===m){total++;z&=mask;if(z===0n)z=M;if(z<min)min=z;if(z<=X){hits++;if(!unique.has(z)){unique.add(z);if(!descent(z))fail.push(String(z))}}return}
for(let s of [-1,0,1]){let v=b[j]+s,cc=changes+(s!==last?1:0);if(v<j||v>b0[j]||v<=prev||cc>maxChanges)continue;dfs(j+1,s,v,cc,(z-w[j]*(1n<<BigInt(v)))&mask)}}
dfs(1,0,0,0,(-w[0])&mask)}
return{m,L,X:String(X),maxChanges,total,hits,unique:unique.size,min:String(min),maxSteps,fail}
}
const allSmall=(N)=>{let S=1n<<128n,F=1n<<32n;function log(d){let p=BigInt(d),z=0n;for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return[z,z+161n]}
let[l2,h2]=log(3),[l3,h3]=log(2),b=[],phase=[];for(let j=0;j<N;j++){let J=BigInt(j)*F,a=J*l3/h2,h=J*h3/l2;if(a!==h)throw Error("phase");b.push(Number(a/F));phase.push(Number(a%F))}
let order=Array.from({length:N-1},(_,i)=>i+1).sort((a,b)=>phase[b]-phase[a]),K=Math.floor(N/20),C=Array(N+1).fill(0n),S0=Array(N+1).fill(0n);for(let cut=-1;cut<order.length;cut++){if(cut>=0)b[order[cut]]++;let dc=Array.from({length:K+1},()=>[0n,0n,0n]),ds=Array.from({length:K+1},()=>[0n,0n,0n]);dc[0]=[1n,1n,1n];ds[0][1]=1n;ds[1][0]=ds[1][2]=1n;
for(let n=1;n<=N;n++){if(n>1){let gap=b[n-1]-b[n-2],nc=Array.from({length:K+1},()=>[0n,0n,0n]),ns=Array.from({length:K+1},()=>[0n,0n,0n]);for(let k=0;k<=K;k++)for(let i=0;i<3;i++)for(let j=0;j<3;j++){if(gap+j-i<1)continue;let kc=k+(i!==j?1:0),ks=k+(j!==1?1:0);if(kc<=K)nc[kc][j]+=dc[k][i];if(ks<=K)ns[ks][j]+=ds[k][i]}dc=nc;ds=ns}
let c=0n,s=0n;for(let k=0;k<=Math.floor(n/20);k++)for(let i=0;i<3;i++){c+=dc[k][i];s+=ds[k][i]}if(c>C[n])C[n]=c;if(s>S0[n])S0[n]=s}}
let decreases=[];for(let n=2;n<=N;n++)if(C[n]<C[n-1]||S0[n]<S0[n-1])decreases.push(n);for(let n=2;n<=N;n++){if(C[n]<C[n-1])C[n]=C[n-1];if(S0[n]<S0[n-1])S0[n]=S0[n-1]}return{C:C.map(String),S:S0.map(String),decreases}
}
console.log(prefix(31,"1000000000",4))
console.log(allSmall(300).decreases)
```

The earlier [fixed-rule factor lemma](https://github.com/eliottcassidy2000/math/commit/9b789b61e4b2e2f1d14f8d5644ce39afba852602) counts one word rather than the union of all phase-rule names. Here an arbitrary empirical edit word can satisfy the local condition without ANY common phase rule. The [marked run-start multinacci transfer](https://github.com/eliottcassidy2000/each-problem/commit/dcb2dd00880015533eddb11d3227941f3b48a251) supplies a distinct motivation for local transition counting, while [September carry discrepancy](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_guards_20260921_discrepancy.md) keeps ordinary arithmetic height in the proof. The local mode may switch by window, not by independent site; high-density and high-variation windows simultaneously are still a different problem. No unrestricted Collatz or Gilbreath claim.
