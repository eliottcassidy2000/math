# A higher-rail cooldown forces half-speed Rule 30 clock growth

[Riemann's first fastest-birth grammar](https://github.com/eliottcassidy2000/math/commit/86c9e12e2b658ec948832a4093a23cfc69b167c8) forbids 111, 11011 and 1101011 in the period-doubling record after period four, yielding a 4/7 speed cap. Keeping all parity rails, not just the first two, forces an exponent-dependent forbidden family. After period four, the first birth of period 2^K takes at least

    2(K−2) − log₂((K+2)/4) − 3

further columns. In particular the asymptotic upper speed in log-period is one half. We do not assert an orbit attaining this bound; the gain is an all-horizon fastest-birth obstruction, not a statement about the maximum delay at horizon 256.

## The higher-rail fold

A column state is the last two binary time sequences, with joint minimal period d=2^k. The next column solves Δc=a OR b, where Δh(t)=h(t)+h(t+1) modulo two. If the derivative has odd weight at period d, the new column is antiperiodic across d, and the next joint period is 2d. Otherwise the next period divides d. For a period-L sequence f, say its m-rail sums vanish if the mod-two sum on every residue class mod m is zero, for m a dyadic divisor of L.

Let f have period dividing L, g flip across L, and h solve Δh=f OR g at period 2L. For 2m dividing L, pair consecutive points on each m-rail of h and telescope their m consecutive differences. For the rail r mod m this gives the sum of Δh(t+u) over t≡r mod 2m and 0≤u<m. Fold t with t+L; since f repeats and g flips, the paired OR is 1+f(t+u). Thus the new m-rail sums are the sum of m consecutive 2m-rail sums of f, plus L/2 modulo two. When 4 divides L, that constant vanishes.

After two consecutive doublings from d≥4, the newly made columns c and e flip across d and 2d, respectively. The next step is quiet because the doubled copy of c contributes the parity of its d ones modulo two, which is zero. Let f be its output at period 4d. Apply the pairing formula with L=2d and m=d/2. The d-rail sums of c over 2d are all 1 by antiperiodicity. Their sum over m residues is m=d/2, also even. Thus f has vanishing d/2-rail sums. This is the exact initial cooldown budget.

If the next two steps are one isolated doubling and one quiet step, write g for the new doubled column and h for the quiet output. The same pairing formula propagates vanishing m-rail sums of f to vanishing m/2-rail sums of h whenever m≥2. In particular the quiet output retains even total weight after s repetitions of this isolated pattern for all 0≤s≤k−1. The immediate second of two further doubles would require that quiet output to have *odd* weight, by the original half-period fold. Therefore

    11(01)^s 0 11 is forbidden when s < k,

where k is the log-period before the first 11. For k=2 this recovers the two fixed long forbidden words; for k≥3 it also forbids the putative 4/7-saturating bridge with two isolated doubles. The fold also refutes 111 at any exponent at least two.

## A potential accounting that allows period drops

Work from the last activation at exponent 2 before the target if the log-period ever drops below two. Mark 1 on a doubling and 0 otherwise. Split the history into complete blocks from the start of each 11 up to, but not including, the next start of 11; keep the initial and final fragments separately. Because 111 is excluded, any complete block contains 2+s doublings with s isolated ones, and at least s+1 zeros. Let D be the total downward jumps of the log-period in the block, let δ be its net exponent gain, and let ℓ be its length. Then 2δ−ℓ≤1−2D. If there is an extra zero and no drop, the excess is nonpositive. If there is a drop, even the upper bound 1−2D is at most −D; log₂(k+2) cannot decrease by more than one per unit exponent drop. Finally if there is no extra zero and no drop, the block must be 11(01)^s0, and the extra-rail rule forces s≥k. So the new exponent is at least 2k+2 and log₂(k+2) increases by at least one. In all cases 2δ−ℓ is at most the increase of log₂(k+2).

The initial fragment has no adjacent ones, hence excess at most one before drops. The final fragment contains at most its opening pair plus isolated ones, hence at most two. Their respective excesses after drops are bounded by the same logarithmic increment plus one or two. Summing telescopes and gives the claimed bound. This argument does not need minimal pair periods to be monotone.

The logarithmic loss is exact **for this grammar alone**. Starting at exponent k=2, concatenate packets 11(01)^k0 and update k to 2k+2 between successive packets. This formal history obeys every displayed forbidden pattern, saves exactly one site against twice the exponent gain per complete packet, and has one packet per unit increase of log₂(k+2). This is not a physical Rule 30 seed; removing that logarithmic loss would require another constraint.

## Independent checks of the rail formula

The following deterministic pseudo-random replay starts from arbitrary columns at each named period, tests the double motif whenever present, and checks the propagation for the isolated doubles that actually occur. It is not used to justify the analytical bound.

```js
const par=(a)=>a.reduce((s,b)=>s^b,0);
const phase=(rhs,c0)=>{
 if(par(rhs))return null;
 const c=[c0];for(let t=1;t<rhs.length;t++)c[t]=c[t-1]^rhs[t-1];return c;
};
const or=(a,b)=>a.map((v,i)=>v|b[i]), dup=a=>a.concat(a);
const rails=(a,m)=>Array.from({length:m},(_,i)=>par(a.filter((_,j)=>j%m===i)));
let z=53687, count=0;
function bits(d){return Array.from({length:d},()=>((z=Math.imul(z,1664525)+1013904223|0)>>>27)&1);}
for(let d of [4,8,16,32,64,128,256])for(let n=0;n<1000;n++){
 const a=bits(d),b=bits(d);let w=or(a,b);if(!par(w))continue;
 const c=phase(dup(w),n&1);w=or(dup(b),c);if(!par(w))continue;
 let e=phase(dup(w),n>>1&1),f=phase(or(dup(c),e),n>>2&1);
 if(!f||rails(f,d/2).some(Boolean))throw Error("base");
 for(let m=d/2;m>=1;m/=2){
  if(rails(f,m).some(Boolean))throw Error("induction");
  w=or(e,f);if(!par(w))break;
  const g=phase(dup(w),n&1);const h=phase(or(dup(f),g),n>>1&1);
  if(!h)throw Error("second double after even f");
  e=g;f=h;
 }
 count++;
}
console.log(count);

```
