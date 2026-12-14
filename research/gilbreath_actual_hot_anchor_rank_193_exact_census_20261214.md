# A genuinely hot composite escapes 193 prime-launch ranks on each side

The [power-rank obstruction](https://github.com/eliottcassidy2000/math/blob/50bfa267cf8a5ae603ec31ea0fe3c19c0fc98299/research/gilbreath_polynomial_prime_rank_factor_bank_obstruction_20261214.md) proves infinitely many rough corridors for a predetermined mask and gives one actual fold-selected example at radius ten. This census tests the **actual** fold-selected earlier addresses on all consecutive-prime launches with successor below 2,000,000, in the same one-short reserve convention. This is a finite barrier for local factor sharing, not a new claim about the genuine Gilbreath apex.

## The exact clearance radius

For an odd composite n with least prime factor ℓ, the closest sharing labels on either side are n−2ℓ and n+2ℓ (for n−2ℓ>0). Their gcd with n is ℓ. Any closer distinct odd label would have a positive half-difference below ℓ, which no prime factor of n could divide. Fix the anchor interval [p_(i−K), p_(i+K)+12] around launch p_i and admit every odd label except n itself. The marked labels considered here lie in the interval once K≥1. To avoid both first sharing labels it suffices and is necessary to keep the left endpoint strictly above n−2ℓ and the right endpoint strictly below n+2ℓ. Two binary searches on the actual prime list give the exact radius. A negative result means that even K=0 fails at at least one end of the chosen padded interval; it is not recorded as a clearance radius.

## Exact finite results

Take the old right-edge prefix d ending at the last driver greater than 1. Compute its sum S and excess radius R by iterating r↦max(d,r−d). Keep launches where R≥2 and the actual next half-gap g lies in the ray core [0,S] and is already at or below height H=R−1 after d. An earlier half-gap a is hot when its height exceeds H. Within the core its height is always at most R, so equality to R is the exact test. The binary suffix beyond d is not artificially changed in the real triangle; H represents a hypothetical reserve one short of full-band cooling.

The certified scan checks 148,930 consecutive updates, with 111,402 eligible paid corridors and 116,865 earlier hot composite labels **before any wheel exclusions**. The largest exact clearance is **193** at P=1,750,297→1,750,319. Its hot address a=8 gives n=1,750,313=1319·1327; the real successor g=11 is paid at the trial cap H=1. The 193-rank interval with padding is [1,747,721,1,752,949], lying strictly between n−2·1319 and n+2·1319. The 194-rank interval contains a sharing witness. The largest least factor in the census, 1399, occurs at a different launch, 1,990,759, where the clearance is only 191. Thus the rank-extremal mark need not maximize the least factor.

Replay stores 192 old right-edge entries and verifies radius and endpoint ≤1 at the cut for each real update, as in the [excess-fiber certification](https://github.com/eliottcassidy2000/math/blob/6b1466a383c1f7f804b62f2c525308a82ff0faa7/research/gilbreath_critical_escape_excess_fiber_profile_20261214.md). This makes every unrecorded driver binary inductively, without assuming Gilbreath. It computes the last nonbinary driver exactly. Sieve extent includes all endpoints needed at the reported extremum. For the upper bound, discard horizons beyond the final stored prime on the right using the rank inequality in the program: the extra 4000 integers keep all possible sharing boundaries for the scan in view, since every composite tested has least factor at most sqrt(2,000,000).

~~~js
const compute=()=>{const N=2004000,limit=2000000,W=192,pad=12,spf=new Int32Array(N+1),p=[];
for(let n=2;n<=N;n++)if(!spf[n]){p.push(n);for(let j=n*n;j<=N;j+=n)if(!spf[j])spf[j]=n;}
function low(t){let l=0,r=p.length;while(l<r){let m=(l+r)>>1;if(p[m]<t)l=m+1;else r=m;}return l;}
function F(a,edge,C){for(let j=0;j<C;j++)a=Math.abs(a-edge[j]);return a;}
let old=new Int32Array(W),row=new Int32Array(W),n=0,best=null,mx=null,marks=0,tested=0;
for(let i=2;p[i+1]<=limit;i++){
 const P=p[i],g=(p[i+1]-P)/2,k=Math.min(n,W);
 let C=0;for(let j=0;j<k;j++)if(old[j]>1)C=j+1;
 let R=0,S=0;
 for(let j=0;j<C;j++){const d=old[j];S+=d;R=Math.max(d,R-d);}
 if(R>=2&&g<=S&&F(g,old,C)<R){
  tested++;
  for(let a=1;a<g;a++)if(F(a,old,C)===R){
   const x=P+2*a,l=spf[x];if(!l)throw Error('candidate prime');marks++;
   const K=Math.min(i-low(x-2*l+1),low(x+2*l-pad)-1-i);
   if(!best||K>best.K)best={P,next:p[i+1],g,a,x,l,K,L:p[i-K],H:p[i+K]+pad,d:Array.from(old.slice(0,C)),R,S};
   if(!mx||l>mx.l)mx={P,next:p[i+1],a,x,l,K};
  }
 }
 let v=(P-p[i-1])/2,b=v;row[0]=v;
 for(let j=0;j<Math.min(n,W-1);j++){v=Math.abs(v-old[j]);row[j+1]=v;b=Math.max(old[j],b-old[j]);}
 if(b>1||v>1)throw Error('uncertified old edge at '+P);
 [old,row]=[row,old];n++;
}
return {best,mx,marks,tested,n};
};
const z=compute();
if(z.n!==148930||z.tested!==111402||z.marks!==116865||
   z.best.K!==193||z.best.x!==1750313||z.mx.l!==1399||z.mx.K!==191)
 throw Error(JSON.stringify(z));
console.log(z);
~~~

Open step: give an infinite lower bound on the frequency or clearance of **fold-selected** hot addresses, or prove that enough true binary suffix payments make those addresses irrelevant before the actual successor. Neither follows from the finite maximum.
