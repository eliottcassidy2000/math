# A last-gap wheel bounds depth-two divisible runs

[Littlewood's depth-one rail](https://github.com/eliottcassidy2000/math/blob/ef6635564cb07af403983e4c193bf6d2eefee04e/research/littlewood-gilbreath-divisible-rail-sharp-wheel-cutoffs.md) has a fixed congruence class of raw half-gaps. At depth two the raw half-gaps need not have that property. Keep the last actual half-gap as a state instead.

For consecutive prime sites starting above 19, with half-gaps at most 9, a run of depth-two entries divisible by 3 has length at most **152**. This is an unconditional cutoff in the specified cap; it includes zero entries and is not asserted sharp. The row here starts with the positive half-gaps as depth zero. The unscaled prime-difference row gives the same divisibility test since 2 is a unit mod 3.

Write each site as x+2a, with a increasing, and translate the a-coordinates by x·2⁻¹ simultaneously at the odd primes p≤19. By CRT the translated coordinates must be wheel units. The wheel has gaps greater than 9 and no permissible path crosses one. If the depth-two entries are all divisible by 3, the depth-one entries |d−e| all share some residue r in {0,1,2}. Thus on a unit at position x with last gap d∈[1,9], extend the maximum length among states (x−d,e) with |d−e|≡r mod 3. A single edge can start any register r. This covers all ordered gap paths, including paths that skip available wheel sites and paths with equal neighboring gaps.

The exact maximum number of **gaps** in one component of the wheel, for each r, is:
```
primes through      r=0   r=1   r=2
13                   67   185    54
17                   63   179    40
19                   62   154    40
```
A word with L depth-two cells uses L+2 gaps. Hence the cap 152 follows, and the all-equal raw residue branch is not the only bottleneck. The 154-gap number is a path passing this finite wheel, not a claim of full-prime template admissibility or actual consecutive realization.

## Exact replay

A cyclic gap >9 lets one scan one translated full period. Only the previous nine sites are needed. Each state is indexed by the *named last gap*, not only its residue. This is the same distinction as the [fence replay's named registers](https://github.com/eliottcassidy2000/math/blob/416869617818103c1e5f8ae07dd185bd78020250/research/heraclitus-gilbreath-optimal-fence-named-read-erasure-budget.md): losing a register loses an exact test at the next step.

```js

function scan(H,ps){
 const W=ps.reduce((a,b)=>a*b,1), open=new Uint8Array(W).fill(1);
 for(const p of ps)for(let i=0;i<W;i+=p)open[i]=0;
 let prev=-1, cut=-1,first=-1;
 for(let x=0;x<W;x++)if(open[x]){if(first<0)first=x;if(prev>=0&&x-prev>H)cut=x;prev=x;}
 if(cut<0&&first+W-prev>H)cut=first;
 if(cut<0)return null;
 const D=Array.from({length:H+1},()=>new Uint16Array(3*(H+1))),best=[0,0,0],last=[0,0,0];
 for(let x=cut;x<cut+W;x++){
  const out=D[x%(H+1)];out.fill(0);if(!open[x%W])continue;
  for(let d=1;d<=H&&x-d>=cut;d++)if(open[(x-d)%W]){
   const from=D[(x-d)%(H+1)];
   for(let r=0;r<3;r++){
    const i=r*(H+1);let b=1;for(let e=1;e<=H;e++)if(Math.abs(e-d)%3===r&&from[i+e])b=Math.max(b,from[i+e]+1);
    out[i+d]=b;if(b>best[r]){best[r]=b;last[r]=x;}
   }
  }
 }
 return {W,best,last};
}

const all=[[3,5,7,11,13],[3,5,7,11,13,17],[3,5,7,11,13,17,19]];
const got=all.map(P=>scan(9,P).best);
if(JSON.stringify(got)!=="[[67,185,54],[63,179,40],[62,154,40]]")throw Error(got);
```

## Actual consecutive primes through 100 million

The exact finite scan starting above 19 and imposing the same half-gap cap nine observed:
```
r   depth-two cells   first and last prime of first maximizing window
0          8                     4669303–4669447
1         13                      128923–129049
2          8                     2812153–2812241
```
The r=1 witness has half-gaps (8,1,5,4,5,1,5,1,2,3,4,5,6,7,6). Its second difference row has 13 terms, of which nine are zero and four are 3. All three named prime intervals were separately checked by trial division, including each omitted odd integer. The scan has 5,761,454 odd primes in range. These exact finite observations are separate from both the unconditional 152-cell ceiling and [Parmenides's positive-only ceiling](https://github.com/eliottcassidy2000/abstract-structures/blob/26d5cb9c8d00ae99f14fefa086e079f09f9086c6/abstract-concepts/gilbreath-positive-depth-two-mod-three-wheel.md). [Neményi independently uses the last-gap state for smaller caps](https://github.com/eliottcassidy2000/math/blob/5a85ff4509eda45e2290e90a6802063b3203d6e3/research/nemenyi-gilbreath-depth-two-divisibility-wheel-and-actual-attainments.md).

```js

function actual(N){
 const u=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!u[p>>1])for(let x=p*p;x<=N;x+=2*p)u[x>>1]=1;
 let last=0,old=0,r=-1,n=0,start=0,prevStart=0, out=[null,null,null],count=0;
 for(let p=3;p<=N;p+=2)if(!u[p>>1]){
   count++;
   let d=(p-last)/2;
   if(last<=19||d>9){r=-1;n=0;old=0;}else if(!old){n=1;start=last;old=d;}else{
    const R=Math.abs(d-old)%3;
    if(n===1||R===r)n++;
    else{n=2;start=prevStart;}
    r=R;old=d;
    const z=out[r];if(!z||z[0]<n-2)out[r]=[n-2,start,p];
   }
   prevStart=last;last=p;
 }
 return {count,out}
}

const data=actual(100000000);
if(JSON.stringify(data)!=='{"count":5761454,"out":[[8,4669303,4669447],[13,128923,129049],[8,2812153,2812241]]}')throw Error(JSON.stringify(data));
```
