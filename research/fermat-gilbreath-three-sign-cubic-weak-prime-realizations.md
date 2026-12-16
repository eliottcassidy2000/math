# Actual prime windows realize the minimum-sign cubic board if ties are allowed

For the width-eight zero-mixed, single-rank-two stencil, the [strict three-sign wheel optimum](https://github.com/eliottcassidy2000/math/blob/761ea9f592e66b7026d161bcea90e03e8bd85b69/research/gilbreath-three-sign-cubic-packet-sharp-prime-wheel-span.md) is only an endpoint-admissible tape. Here is a different, unconditional result: **actual consecutive primes realize the minimum-sign board with ties**. In the earliest such window, all three minority labels sit on ties. A later window has two genuine reversals and only one minority label on a tie. Neither is a strict three-reversal realization.

Number comparison rows from 1 and columns from 0, with the sign of right parent minus left parent. The eight minimum-price patterns have three minority labels: choose either columns {0,3} or {1,2} at row 4, then one of columns {0,1} at row 6, and choose the majority orientation. This follows from the [minimum-price characterization](https://github.com/eliottcassidy2000/math/blob/8e9a090d3c2072c59a59bc016ef8cc3842ce5eb9/research/gilbreath-minimum-sign-quadratic-cubic-probe-transition.md): both four-source blocks are positive-rank with opposite third-difference stencils. Alternatively, enumerate three minority coordinates and apply the width-eight zero-mixed and rank-two tests from the [prime alphabet census](https://github.com/eliottcassidy2000/math/blob/ce16d07753699f69897b8716aa094c4eb5ae0d35/research/littlewood-gilbreath-zero-mixed-complete-prime-alphabet.md). The unfurled coefficient row is ±(1,−3,3,−1,−1,3,−3,1), that is ±(1−z)^3(1−z^4), so its virtual probe vanishes on degrees zero through three.

## Two checked witnesses

* First weak occurrence, primes **5647409, 5647457, 5647471, 5647483, 5647493, 5647501, 5647507, 5647511, 5647513**. The gaps are (48, 14, 12, 10, 8, 6, 4, 2). Take positive minority signs at (4,1),(4,2),(6,0). All three are ties. Elsewhere the comparisons are nonpositive, and the local apex is 32.
* Strongest weak occurrence through 10^9, primes **668374957, 668374991, 668375011, 668375023, 668375033, 668375041, 668375047, 668375051, 668375053**. The gaps are (34, 20, 12, 10, 8, 6, 4, 2). Take positive minority signs at (4,0),(4,3),(6,0). The first and third are genuine positive differences; (4,3) is a tie. The signed comparison rows are ([-1,-1,-1,-1,-1,-1,-1], [-1,-1,0,0,0,0], [0,-1,0,0,0], [1,-1,0,0], [0,-1,0], [1,-1], [0]), where 0 means an actual tie before the assigned sign. The local apex is 0.

Trial division of every integer between the first and last listed prime of each witness gives precisely the listed primes. For a tie, choosing either sign recovers the same true next entry (zero), so the weak lift is exact on the actual window. The moment assertion concerns the resulting frozen response to *other* input vectors, not the apex value on these gaps.

## Finite census

Through 10^9, the segmented sieve checks 50,847,525 odd-prime eight-gap windows. Exactly 70 fit a minimum-price sign pattern when ties can be assigned. Of those, 69 have no genuine minority reversal and one has two. None has all three. Count each window once, even if it fits several sign completions.

A separate strict audit of the two exact rank-two cubic coefficient rows using the [billion-range replay](https://github.com/eliottcassidy2000/math/blob/ce16d07753699f69897b8716aa094c4eb5ae0d35/research/littlewood-gilbreath-zero-mixed-complete-prime-alphabet.md) gives 566 and 176 windows, respectively, and minimum observed minority count 6 for each. For example the nine consecutive primes from 39,227,359 to 39,227,597 with gaps (28,12,8,6,106,50,24,4) attain six. In that replay the positive-sum-gauge row keys are 4111200 and 1653600; that gauge alternates coefficient signs relative to the usual difference stencil. So the stencil occurs strictly, but not at its minimum frozen sign price in the scanned range.

```js
function run(MAX){
const masks=[35913728,232521727,69468160,198967295,35127296,233308159,68681728,199753727],P=Math.floor(Math.sqrt(MAX)),T=1<<20,V=new Uint8Array(P+1),ps=[];
for(let p=2;p<=P;p++)if(!V[p]){if(p>2)ps.push(p);for(let t=p*p;t<=P;t+=p)V[t]=1;}
const a=new Int32Array(8),g=new Int32Array(16),hit=[],seen=[0,0,0];let prev=0,np=0,pos=0,windows=0;
function inspect(end){let inc=true,dec=true;for(let i=0;i<7;i++){let x=g[pos+i],y=g[pos+i+1];if(y<x)inc=false;if(y>x)dec=false;if(!inc&&!dec)return;}
seen[0]++;let plus=0,minus=0,j=0;
for(let i=0;i<8;i++)a[i]=g[pos+i];
for(let len=7;len>=1;len--){for(let i=0;i<len;i++){const d=a[i+1]-a[i];if(d>0)plus|=1<<j;if(d<0)minus|=1<<j;j++;a[i]=Math.abs(d);}
if(len>=5&&((inc&&minus)||(dec&&plus))&&(inc!==dec))return;}
seen[1]++;
const ok=masks.filter(m=>(m&plus)===0&&(m&minus)===minus);if(ok.length){seen[2]++;hit.push([end,[...g.slice(pos,pos+8)],ok,plus,minus,a[0]]);}
}
for(let lo=3;lo<=MAX;lo+=2*T){const hi=Math.min(MAX,lo+2*(T-1)),C=new Uint8Array(1+((hi-lo)>>1));for(const p of ps){if(p*p>hi)break;let q=Math.max(p*p,Math.ceil(lo/p)*p);if(!(q&1))q+=p;for(let k=(q-lo)>>1;k<C.length;k+=p)C[k]=1;}
for(let k=0;k<C.length;k++)if(!C[k]){const p=lo+2*k;np++;if(prev){g[pos]=g[pos+8]=p-prev;pos=(pos+1)&7;if(np>=9){windows++;inspect(p)}}prev=p;}}
return {MAX,np,windows,seen,hit};}
const f=run(1e9);
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const hist={};
for(const h of f.hit){const k=Math.min(pop(h[3]),pop(h[4]));hist[k]=(hist[k]??0)+1;}
if(f.windows!==50847525||f.hit.length!==70||hist[0]!==69||hist[2]!==1)throw Error("census");
if(f.hit[0][0]!==5647513||f.hit.find(h=>Math.min(pop(h[3]),pop(h[4]))===2)[0]!==668375053)throw Error("witness");
```

The CRT construction with [all interior positions forced composite](https://github.com/eliottcassidy2000/math/blob/6334b5dc0da6dc773412ef78be43d0182f9de8c6/research/gilbreath-three-sign-cubic-prime-wheel-full-cover.md) addresses the remaining strict problem conditionally. These local weak certificates neither settle the strict problem beyond the sieve nor say anything about the first-prime wall.