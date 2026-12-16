# The fourteen-switch wheel fits in 10,116; padding 15 suffices at all sizes

**Admissibility only.** Retain Weil's [variable-height two-layer switch layout](https://github.com/eliottcassidy2000/math/blob/61284752dd0b4d9235d6ab9d924f51b9ce968e36/research/weil-gilbreath-variable-switch-wheel-16080.md), not a claim about consecutive-prime realization. For the fourteen-switch layout at depth 61, the following common wheel has raw span **10,116** and largest individual raw gap **642**, improving the previous 16,080 and 1,260 benchmarks:
```
h=15,   z=1478422481,
a=(33,69,216,264,90,207,93,177,258,306,282,84,51,39).
```
The union has 77 candidate sites. It omits zero at every prime at most 77 by direct replay, and cardinality handles the rest. The value z only witnesses admissibility, not primality. All 16,384 switch words give the same two complete oriented overlap records, and turning any one switch changes the apex parity.

## Span first, largest gap second at the named origin

For a pair of consecutive pair-start positions s,t in half-units, the midpoint tests and three destination tests are the same as in Weil's program. Bounding a above by A introduces one lower predecessor cut:
```
7h ≤ t−s ≤ 2A+3h.
```
This is a band in the old parity bitset, so the original reachability argument is still exact with an extra mask. The initial/terminal padding accounts for 12h raw width, and with fourteen odd strides any raw span is a multiple of four. For h=15 and the single named z above, no span at most 10,112 is feasible. At 10,116, no A≤305 is feasible, whereas the displayed A=306 solution realizes that cap. These are **lexicographic optima for the fixed origin**, not bounds over all origins. A seeded scan beyond the older bounded origin search found the new z; the certificate only needs to verify that final chart.

## Exact minimal odd padding at every number of switches

The source's six consecutive h-spaced half-addresses at the terminal seam force 3|h and 5|h. Thus h=15 is the first possible odd padding. The following supplies the missing uniform construction and shows that **every odd multiple of 15 is admissible padding for every number of switches**, with polynomial span in the number of switches for fixed h.

Write a=hv, v≥2. If 7|h every gadget position already shares one residue mod 7, which we take nonzero. Otherwise measure raw residues in units of h modulo 7. Choose the first pair-start at S=1. The initial padded addresses S−6,S−4,S−2,S are nonzero. Choose v≡5 mod 7 for the first switch and v≡2 mod 7 for every later switch. The new candidate residues lie at
```
S+2v, S+2v+2, S+4v+2, S+4v+4, S+4v+6.
```
The first step supplies (4,6,2,4,6) modulo 7 and ends at S=6. Every remaining step supplies (3,5,2,4,6) and returns to S=6. The terminal addresses S+2,S+4,S+6 are 1,3,5. This keeps one common permissible residue at 7, rather than requiring 7 in the padding. At 2,3,5 the initial CRT witness is a unit and all offsets are multiples of the place.

Choose the starting address by CRT to make the four initial addresses units at every additional prime up to the union size 5M+7. At each step choose v in its specified mod-7 progression (or any progression if 7|h). At a prime ℓ≥11 not dividing 2h, substituting this progression preserves invertibility of each v coefficient; the at-most-eight new endpoint and midpoint forms forbid at most eight residue classes. At primes dividing h the raw offsets all coincide and are already safe. The [existing lower-bound sieve for variable strides](https://github.com/eliottcassidy2000/math/blob/d014880c47a40995685010e623ecc54c38871c7c/research/gilbreath-variable-hidden-switch-wheel-polynomial-span.md) thus applies unchanged in the progression parameter. It gives polynomially bounded v at each step uniformly in the previous starts. This proves sufficiency of padding 15 at every size. Only the layouts at the relevant Lucas depths are asserted to have the original marked parity toggle; the mod-7 padding calculation itself works for any number of gadgets. No actual next-prime or prime-2 wall claim follows.

## Three archive mechanisms

- [Prime-ending circulation](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) suggests keeping a traversable local phase rather than forcing every small prime into the stride. Modulo 7 the first step enters a genuine admissible loop; that does not produce prime-transition statistics.
- [Guarded ternary allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) keeps fixed separator addresses and named internal marks. We put both alternative midpoints through the arithmetic checks, rather than only testing the common endpoints.
- [Coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) distinguishes existence of a coherent family from optimizing each physical edit independently. A gap ceiling changes the set of viable predecessor edges; optimizing span and then largest gap keeps one common path.

## Exact bounded-chart and overlap replay

```js

const ps=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73], M=14;
function work(h,z,cap,amax=cap){
 const good=x=>ps.every(p=>x%p!==0);
 if(![z,z+2*h,z+4*h,z+6*h].every(good))return;
 const K=Math.floor(cap/2)-6*h, unit=Array.from({length:Math.max(0,K+3*h+1)},(_,i)=>good(z+6*h+2*i));
 let B=0n;for(let i=0;i<=K;i++)if(unit[i]&&unit[i+h])B|=1n<<BigInt(i);
 const masks=Array.from({length:Math.ceil(K/2)+3},(_,i)=>(1n<<BigInt(i))-1n);
 let R=1n,parents=[];
 for(let j=1;j<=M;j++){
  const oldParity=(j-1)%2,newParity=j%2,prev=Array(K+1).fill(-1);let next=0n;
  for(let t=7*h*j;t<=K-7*h*(M-j);t+=2){
   if(t%2!==newParity)throw Error();if(!(unit[t]&&unit[t-h]&&unit[t-2*h]))continue;
   if(j===M&&!(unit[t+h]&&unit[t+2*h]&&unit[t+3*h]))continue;
   const c=(t+oldParity-3*h)/2, lim=Math.floor((t-7*h-oldParity)/2);
   const floor=Math.max(0,Math.ceil((t-2*amax-3*h-oldParity)/2)); const Z=R&(B>>BigInt(c))&masks[lim+1]&~masks[floor];if(!Z)continue;
   const i=(Z&(-Z)).toString(2).length-1;prev[t]=2*i+oldParity;
   if(j===M){
    const AA=[];let x=t;
    for(let a=M;a>=1;a--){const y=a===M?prev[x]:parents[a-1][x];AA.unshift((x-y-3*h)/2);x=y;}
    if(x!==0)throw Error("parent");
    return {h,z,span:2*(t+6*h),A:AA};}
   next|=1n<<BigInt((t-newParity)/2);
  }
  if(!next)return;R=next;parents.push(prev);
 }
}

const h=15,z=1478422481,A=[33,69,216,264,90,207,93,177,258,306,282,84,51,39];
if(work(h,z,10112)||work(h,z,10116,305)||work(h,z,10116,306)?.span!==10116)throw Error('labeled optimum');
const fold=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const sig=a=>[a[0],a.at(-1),a.reduce((s,x)=>s+x,0),...a.slice(1).map((x,i)=>Math.min(x,a[i]))].join();
const U=new Set();let old=null,base=0;
for(let mask=0;mask<1<<14;mask++){
 let a=[h,h,h], q=0;
 A.forEach((x,j)=>{const b=mask>>j&1;q^=b;a.push(...(b?[x+h,x]:[x,x+h]),h,h);});
 a.push(h,h,h);let s=z;U.add(s);for(const x of a){s+=2*x;U.add(s);}
 let b=fold(a),stamp=sig(a)+';'+sig(b);if(old===null)old=stamp;else if(stamp!==old)throw Error('stamp');
 while(b.length>1)b=fold(b);if(!mask)base=b[0]&1;if((b[0]&1)!==(base^q))throw Error('parity');
}
if(U.size!==77||Math.max(...U)-Math.min(...U)!==10116||[...U].some(x=>!(x%2)||ps.some(p=>x%p===0)))throw Error('wheel');
```
