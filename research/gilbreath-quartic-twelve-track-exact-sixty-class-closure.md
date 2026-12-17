# Anchored quartic wheel: the twelve-track palette has exactly sixty compatible residue classes

Start from [Euler's two anchored span-68 palettes](https://github.com/eliottcassidy2000/math/blob/6a4ae5ca05bd35865282086ccafb6d9a262a083f/research/gilbreath-quartic-anchored-eight-to-twelve.md), with core D={0,2,6,8,30,32,36,38}. Let R=D∪{60,62,66,68}, use primes 3,5,7,11,13, period Q=15015, and f(j)=j⁴+3j.

**Exact closure.** An offset class can be adjoined to R iff it is one of these sixty classes:
```
{30,32,36,38} + 1155·{0,…,12}   (52)
or {0,2,6,8,60,62,66,68}.        (8)
```
All sixty classes work **simultaneously**. The left palette follows by reflection d↦38−d, which here also gives the translation d↦d−30 of the twelve-track set and its closure. This is an exact maximal set conditional on retaining the named twelve-track palette, not a global maximum around just the eight-track core. Different integers in the same residue class do not count as different classes.

With all twelve coordinates pinned, the first genuinely new thirteenth even offset has minimum resulting span **2340**. Positive additions differ from one of 30,32,36,38 by a positive multiple of 2310, with smallest 2340. Negative additions have maximum −2272 and also give span at least 68−(−2272)=2340. Both endpoints are attained. Repeating an existing class would require a nonzero even shift by a multiple of 15015, and cannot improve the span. The sixty classes can all be represented by even integers in a pinned interval of span **27728**, also sharp. Each even class has one lift modulo 30030, so the longest gap between cyclic representatives bounds the minimal span below by 30030 minus that gap. Its maximum is 2302, and the complementary arc represented by [−25380,2348] contains the pinned twelve.

**Time scale.** The original twelve have sharp horizon Q with exactly 28 intercepts at which there is only one kill (e.g. b=508, j=11712). The sixty-class closure still has horizon Q but has exactly 112 one-kill phases (e.g. b=58, j=14592). The same worst-time bound hides a fourfold change in the number of phases attaining it.

## Finite proof

For a palette D, let S(D) contain the shifts s mod Q such that every s+d is divisible by some bank prime. Precompute I(x)={j mod Q:f(j)=x mod Q}. The allowed shifts at b are those s∈S(D) with I(s−b) nonempty. The set of addable offsets is the intersection over b of the union over those s of all residues d with s+d divisible by a bank prime. This is exact for a single offset. For a simultaneous set, compute S for that entire set rather than assuming simultaneous extendibility from single-offset tests. Here the original twelve have 24 shifts and their entire closure has 16. The full-period scan also verifies the original twelve-track claim on all 15,015 intercepts (the cited replay's final joint test stops at 2145). No prime occurrence or general Gilbreath bound follows.

```js
const census = D=>{
const P=[3,5,7,11,13], Q=15015;
const m=(x,n)=>(x%n+n)%n, I=Array.from({length:Q},()=>[]);
for(let j=0;j<Q;j++){
 const f=P.map(p=>((j%p)**4+3*(j%p))%p);
 const s=f.reduce((a,x,i)=>{let k=Q/P[i],t=1;while(t*k%P[i]!==1)t++;return a+x*k*t;},0)%Q;
 I[s].push(j);
}
const S=[...Array(Q).keys()].filter(s=>D.every(d=>P.some(p=>(s+d)%p===0)));
let live=[...Array(Q).keys()],hist={},first={},max=0,maxB=null, shrink=[];
for(let b=0;b<Q;b++){
 const joins=S.filter(s=>I[m(s-b,Q)].length);
 const roots=joins.flatMap(s=>I[m(s-b,Q)]).sort((a,b)=>a-b);
 if(!roots.length)return {fail:b};
 hist[roots.length]=(hist[roots.length]??0)+1;if(!first[roots.length])first[roots.length]=[b,roots];
 let g=roots[0]+Q-roots.at(-1);
 for(let k=1;k<roots.length;k++)g=Math.max(g,roots[k]-roots[k-1]);
 if(g>max){max=g;maxB=b;}
 if(live.length>D.length){
 const K=P.map(p=>joins.reduce((w,s)=>w|1<<m(-s,p),0));
 const prev=live.length;live=live.filter(d=>P.some((p,i)=>(K[i]>>d%p)&1));
 if(prev!==live.length)shrink.push([b,live.length]);
 }
}return {S,live,hist,first,max,maxB,shrink};
};
const D=[0,2,6,8,30,32,36,38,60,62,66,68],R=census(D);
const target=[...new Set(Array.from({length:13},(_,k)=>[30,32,36,38].map(d=>d+1155*k)).flat().concat(D))].sort((a,b)=>a-b);
const C=census(target), L=census(D.map(d=>38-d));
if(R.S.length!==24 || R.live.join()!==target.join() ||
 C.S.length!==16 || C.live.join()!==target.join() ||
 R.max!==15015 || C.max!==15015 || R.hist[1]!==28 || C.hist[1]!==112 ||
 JSON.stringify(R.first[1])!=="[508,[11712]]" ||
 JSON.stringify(C.first[1])!=="[58,[14592]]" ||
 JSON.stringify(L.hist)!==JSON.stringify(R.hist))throw Error("closure");
const E=target.map(x=>x%2?x+15015:x).sort((a,b)=>a-b);
if(Math.max(...E.map((x,i)=>(E[(i+1)%60]-x+30030)%30030))!==2302 ||
 !E.every(x=>[x,x-30030].some(y=>y>=-25380&&y<=2348)))throw Error("span");
```
