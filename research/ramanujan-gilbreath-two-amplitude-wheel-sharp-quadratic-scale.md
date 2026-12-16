# Two amplitudes in a constant-filler Pascal dilation: quadratic obstruction and construction

Use the same [nonwrapping Pascal dilation](https://github.com/eliottcassidy2000/math/blob/09b5b97dfb87bc760fac189bfaf5dc515525a6ba/research/fermat-gilbreath-dyadic-submask-first-hit-and-two-block-prime-wheel.md), of dyadic width b and mask j+submask(f). At an odd prime p, suppose p does not divide the filler C. Normalize by C, so the unmarked gap is 1 and the marked gap is x. A block is legal if its b+1 cumulative residues miss at least one class; that is equivalent to choosing some starting residue so no vertex is 0 mod p. Allow each amplitude its own start. Distinct normalized marked steps come from distinct amplitudes modulo p when the nonzero amplitude scale is invertible. Without that last qualification, the prior two-letter proof still rules out the scale-zero case as soon as b≥p−1.

**Upper bound.** If b≥4(p−1) and two distinct marked steps are legal, b≤(p²−1)/2. When neither period drift is zero, b≤(p−1)²/2. In particular the bound for large b is about four times smaller than the earlier sufficient threshold 2(p−1) times the next dyadic factor. At p=3 the exact first impossible dyadic width is already 4, not 8.

**Lower bound.** For powers of two H,t with H≥2 and H+t≤p−1 the width Ht admits two distinct marked steps on a single mask. Therefore the quadratic order cannot be replaced by a subquadratic universal threshold. In particular we get an example of width > (p−1)²/16 for every odd prime p≥5; this does not claim the constant 1/2 is sharp.

## Proof of the obstruction

If all bits are free, the word is uniform and only x=0 can be legal once b≥p−1. Otherwise let h be the place value of the highest nonfree bit. The cyclic mask has period 2h; write f0 for the part of f below h. The marked sites in a period run from j to j+f0 and the wrap gap contains L=2h−1−f0 filler cells, so L≥h. The nonwrapping condition guarantees j+f0<2h as well. In the full length-b word set t=b/(2h). If h≥p−1 and t≥2 there is a full internal run of L unit filler gaps, already illegal. If t=1 then h=b/2≥2(p−1) and even splitting the wrap run in two leaves at least p−1 unit filler gaps on one end. Thus a legal mask has h<p−1 and hence t≥4 by the hypothesis on b.

Write the split of the long wrap run as l leading and r trailing unit gaps per period, with l+r=L. Write δ for the period sum modulo p. Because δ=(number of marked cells)x+(number of filler cells), and the number of marked cells is a power of two, δ is injective as a function of x mod p. On the t−1 internal seams, the visited residues include the integer interval [−r,l] translated by nδ for n=1,…,t−1. If δ≠0 these cover at least min(p,L+t−1) residues: adding the next translate grows the union unless it is shift-invariant and hence full. If L≥p−1 there is no legal block. If t>p−L there is no legal nonzero δ.

Consider equality t=p−L. A missing residue means the t−1 distinct AP origins nδ avoid an interval of length L+1, hence fill its complement, a consecutive interval of length t−1. Here 2≤t−1≤p−2. Translating such an interval by δ overlaps it in at least t−2 points. For an interval of length between 2 and p−2 the overlap is at most length minus two unless δ=±1 (remove points at both ends, or apply the same count to the complementary interval). Consequently only those two drifts can legalize this boundary case. For δ=−1 the internal runs fill [−(t−1)−r,−1+l] mod p, missing exactly l. That residue is hit by the leading endpoint run [0,l]. Thus at most the drift +1 is legal among the *nonzero* drifts.

Thus two nonzero legal drifts require t≤p−L−1, while two distinct legal drifts (at least one nonzero) require only t≤p−L. Since L≥h, maximizing 2h(p−h) over integers h gives (p²−1)/2; maximizing 2h(p−1−h) gives (p−1)²/2 for the two-nonzero case. For p=3, the ten width-four masks give no two steps by the replay; all dyadic widths at least eight are excluded by the preceding original p=3 bound.

## Construction and scope

To obtain the lower bound, use the mask whose marks are the last site in each H-period. It has f=b−H and j=H−1. The first H−1 steps in each period are 1. Choose marked step 2−H or −H modulo p, making total drift +1 or −1. For the first choice the t runs and the terminal endpoint lie in [0,H+t−2]. For the second they lie in [−t,H−1]. The intervals have cardinalities H+t−1 and H+t, below p. Choosing H=t to be the largest power of two at most (p−1)/2 gives the stated quantitative lower bound. Actual positive even gaps with these residues can be used (choose integer representatives); this is still only a wheel construction, not a prime-gap assertion.

The [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b08e862aca7e69475098657a38497805db40b944/abstract-concepts/curried-pascal-zero-defect-horizon.md) explains why the dilation first hit survives scaling. The separate [Banks–Freiberg–Turnage-Butterbaugh theorem](https://www.impan.pl/shop/publication/transaction/download/product/83188) realizes an unknown subsequence from an admissible tuple as consecutive primes, not the whole preferred mask. The construction here neither guarantees an admissible multi-prime tuple nor anchors a prime row at 2. That distinction is what prevents this local quadratic obstruction from deciding Gilbreath.

## Replay
```js

function mod(x,p){return (x%p+p)%p;}
function residues(b,f,j,p,a){let x=0;const seen=new Set([0]);for(let i=0;i<b;i++){
 const mark=i>=j&&(((i-j)&~f)===0);
 x=mod(x+(mark?a:1),p);seen.add(x);
}return seen;}
function legal(b,f,j,p){return Array.from({length:p},(_,a)=>a).filter(a=>residues(b,f,j,p,a).size<p);}
function tally(b,p){let n=0;for(let f=0;f<b;f++)for(let j=0;j+f<b;j++)if(legal(b,f,j,p).length>1)n++;return n;}
function assert(t){if(!t)throw Error("dilation wheel replay");}
assert(tally(2,3)===2&&tally(4,3)===0);
for(const [p,b,n] of [[5,8,2],[5,16,0],[7,16,4],[7,32,0],[11,32,14],[11,64,0],[13,32,44],[13,64,0],[17,64,20],[17,128,0],[19,64,73],[19,128,0]]){
 assert(tally(b,p)===n);
}
function isp(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
for(let p=5;p<90;p+=2)if(isp(p)){
 const h=2**Math.floor(Math.log2((p-1)/2));const b=h*h;
 assert(residues(b,b-h,h-1,p,mod(2-h,p)).size===2*h-1);
 assert(residues(b,b-h,h-1,p,mod(-h,p)).size===2*h);
}

```

## Dyadic refinement: only one possible extra width

Let W(p) be the largest product Ht of two powers of two with H,t≥2 and H+t≤p−1. The one-mark construction realizes W(p). Any large legal b from the upper proof is 2h·t with h+t≤p; here t≥4. If h≥2, the sum h+t is even, so the condition is exactly h+t≤p−1. Thus b≤2W(p). If h=1, then b=2t≤2(p−1); the ceiling b≥4(p−1) rules that case out.

For p≥37 the lower width W(p) already exceeds 4(p−1): put H equal to the largest power of two at most (p−1)/2. If p−1<3H, take H²>(p−1)²/9. Otherwise take the pair (2H,H), yielding 2H²>(p−1)²/8. Both bounds use H≥2. Since p−1≥36, W(p)>4(p−1). It follows that for **every p≥37 the exact maximum width is either W(p) or 2W(p)**. Only the one candidate width 2W(p) requires a mask test; no larger search can change the result. This is a purely one-prime obstruction with independent starting residues allowed.

## Exact test at the remaining candidate width

There is a stronger constructive lower test, also obtained independently in [this one-mark proof](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md). Put the unique mark in each period P after one filler gap (P≥4). With net drift zero the visited interval has P residues. With net drift +1 its t translates and terminal endpoint occupy P+t−2 consecutive residues. Thus the doubled candidate 2W works whenever W=ht for powers of two h,t≥2 with **2h+t≤p+1**.

I exhaustively checked the other direction for all **51 primes from 37 to 300**. The only doubled maxima in that range are **p=47,127,191**, and every one comes from the preceding sufficient condition. For example at 47 take width 512, period 16, 32 copies, and normalized marked steps 32 or 33; at 127 take width 4096, period 64, 64 copies, and marked steps 64 or 65. This suggests a stronger conjecture: the simple factor test is also necessary, so one mark per period always suffices at the optimum. The finite check is not a proof for arbitrary p.

The scan needs not repeat all b physical gaps. At a candidate highest missing bit h, t=W/h, the only possible border lengths are h≤L≤min(p−t,2h−1). For each candidate L and return δ, the t−1 fully internal runs cover the circle unless the largest gap between their AP origins exceeds L+1. Only survivors need a full mask check. The check below constructs the prefix-residue bitmap of one period, rotates it by δ for each period, and adds the final endpoint explicitly. This is the same exact circular-gap simplification used for [noisy Rule 30 windows](https://github.com/eliottcassidy2000/abstract-structures/blob/2e357234cad682b9e18a840e0ae4eb0d3212a0cf/concepts/exact-vs-noisy-traces/rule30-one-anchor-noisy-consecutive-windows.md), but here the gap is between residue starts and there are no faults to correct.

```js

const md=(x,p)=>(x%p+p)%p;
function W(p){let b=0;for(let h=2;h<p;h*=2)for(let t=2;h+t<=p-1;t*=2)b=Math.max(b,h*t);return b;}
function first(p){
 const b=2*W(p);
 for(let h=2;h<p-1;h*=2){
  const t=b/(2*h);if(t<2||!Number.isInteger(t)||t+h>p)continue;
  const gaps=Array.from({length:p},(_,d)=>{let a=[...new Set(Array.from({length:t-1},(_,i)=>(i*d)%p))].sort((a,b)=>a-b);return Math.max(a[0]+p-a.at(-1),...a.slice(1).map((v,i)=>v-a[i]));});
  for(let L=h;L<=Math.min(p-t,2*h-1);L++){
   const low=2*h-1-L;
   const patt=Array.from({length:2*h},(_,v)=>(v&~low)===0?1:0), m=patt.reduce((x,y)=>x+y,0);
   const xs=Array.from({length:p},(_,x)=>x).filter(x=>gaps[md(m*x+2*h-m,p)]>L+1);
   if(xs.length<2)continue;
   for(let j=0;j<=L;j++){
    let win=-1;
    for(const a of xs){
     const d=md(m*a+2*h-m,p);let r=0,S=0n;
     for(let i=0;i<2*h;i++){S|=1n<<BigInt(r);r=(r+(patt[md(i-j,2*h)]?a:1))%p;}
     const SAT=(1n<<BigInt(p))-1n;
     let V=S, step=BigInt(d);
     for(let k=1;k<t&&V!==SAT&&d;k++){S=((S<<step)|(S>>(BigInt(p)-step)))&SAT; V|=S;}
     V|=1n<<BigInt(t*d%p);
     if(V!==SAT){if(win>=0)return [h,t,L,j,win,a];win=a;}
    }
   }
  }
 }
 return null;
}

const out=[];for(let p=37;p<=300;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const w=W(p);let pred=false;for(let h=2;h<p-1;h*=2)if(w%h===0&&w/h>=2&&2*h+w/h<=p+1)pred=true;
 const a=first(p);if(!!a!==pred)throw Error("criterion disagrees at "+p);
 out.push([p,w,!!a,a]);
}
if(out.length!==51||out.filter(x=>x[2]).map(x=>x[0]).join()!=="47,127,191")throw Error("certificate");
console.log(out);

```
