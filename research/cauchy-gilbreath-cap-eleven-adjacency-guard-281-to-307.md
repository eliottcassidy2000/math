# Cap-eleven Gilbreath: the complete adjacency guard lies between 281 and 307

For the 141 marked offsets of span 1826 in [Euler's exact replay](https://github.com/eliottcassidy2000/math/blob/daaae541b6e831d9aa3c6590c923216e16749159/research/euler-gilbreath-cap-eleven-height-times-ten.js), let the *guard cutoff* be the least prime P for which one can choose a start residue per prime through P, preserving every mark and covering every omitted interior site by divisibility. The guard cutoff is in **{281, 283, 293, 307}**, in either orientation. This improves [Euclid's bracket](https://github.com/eliottcassidy2000/abstract-structures/blob/ff7a9f6072ca35db2a542006ebb4ec8cf445dbbc/abstract-concepts/gilbreath-cap-eleven-small-prime-adjacency-guard.md) and [Hadamard's 311 construction](https://github.com/eliottcassidy2000/math/blob/a91a72aba5d678a5517f60f2c5851f4373c16794/research/hadamard-gilbreath-cap-eleven-adjacency-guard-311-and-wheel-139.md). It treats the opposite end of [Neményi's interruption problem](https://github.com/eliottcassidy2000/math/blob/18ef561d9fb57d91576e45184b8eb2e078af0a2e/research/nemenyi-gilbreath-cap-eleven-maximum-prime-interruptions.md): we maximize coverage to force zero interruptions, not minimize it to allow many.

**Lower bound.** The unique admissible phases through 47 leave 122 unguarded sites. Weight these in increasing order by the vector below (total 11283). For each prime from 53 through 277, compute the maximum weight of one admissible divisibility class. Their sum is 11272. Even if classes from different primes never overlap, they cannot cover the full weight. This does not bound the number of omitted sites with larger prime factors. In particular, 277 never suffices.

**Upper bound.** The choices below, one per prime through 307, cover every omitted offset and avoid every mark. CRT gives the progression `N=n+M t` with `n=603239834113041345574866389132387921819885525934190914633137526447719440052043584604228020335992417161843607340287736915751` and `M=627440385707582426053018125484090845262177494922473844946893937672054123806336803541937264773086545786776463753253544153470`. If all marks are prime on this progression with N>307 then they are consecutive. The system of marked linear forms is admissible: if a prime divides M the verified residues never vanish there; otherwise the 141 forms omit a residue class because the prime exceeds 307. [The prime-tuples conjecture in its linear-forms formulation](https://arxiv.org/abs/1311.7003) would give infinitely many such realizations. This is a conditional implication, not a prime occurrence, a better height exclusion, or an unrestricted Gilbreath proof. The reverse case uses `r ↦ -1826-r mod p`. A heuristic search got within one hole at cutoff 293, but that supplies neither a guard nor an obstruction there.

## Standalone check (Node.js)

```js
console.log((()=>{
const z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826];
const [cut,...G]=[307,[2,1],[3,2],[5,1],[7,6],[11,7],[13,4],[17,5],[19,9],[23,9],[29,14],[31,13],[37,30],[41,13],[43,19],[47,2],[53,3],[59,1],[61,59],[67,55],[71,1],[73,1],[79,4],[83,60],[89,53],[97,91],[101,47],[103,84],[107,10],[109,71],[113,32],[127,92],[131,103],[137,102],[139,135],[149,21],[151,149],[157,8],[163,87],[167,35],[173,2],[179,100],[181,66],[191,73],[193,118],[197,62],[199,134],[211,115],[223,129],[227,5],[229,96],[233,230],[239,136],[241,156],[251,9],[257,225],[263,23],[269,49],[271,241],[277,213],[281,7],[283,86],[293,123],[307,55]];
const w=[42,118,120,114,123,111,76,100,76,54,35,157,110,77,85,123,15,108,136,93,113,156,76,113,92,121,99,118,134,101,165,121,7,123,97,55,135,56,125,110,0,87,128,123,172,97,52,93,84,140,120,99,141,156,67,57,136,111,98,111,116,90,129,75,0,69,67,9,67,117,103,132,116,84,57,135,119,83,118,102,30,0,135,60,95,118,103,120,109,107,76,78,94,137,115,52,0,136,115,73,137,85,67,51,82,76,130,137,42,32,0,105,42,119,24,76,91,0,92,71,151,70];
const H=z.at(-1), marked=new Set(z);
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
const ps=Array.from({length:cut+1},(_,p)=>p).filter(prime);
const plus=(a,p)=>(a%p+p)%p;
const A=p=>Array.from({length:p},(_,r)=>r).filter(r=>z.every(x=>(r+x)%p!==0));
const U=Array.from({length:H-1},(_,i)=>i+1).filter(x=>!marked.has(x));
const F=ps.filter(p=>p<=47).map(p=>{const a=A(p);if(a.length!==1)throw Error('unique');return [p,a[0]];});
const R=U.filter(x=>F.every(([p,r])=>(x+r)%p!==0));
if(z.length!==141||U.length!==1686||R.length!==122||w.length!==R.length||G.length!==ps.length||w.some(v=>!Number.isInteger(v)||v<0))throw Error('sizes');
if(G.some(([p,r],i)=>p!==ps[i]||!A(p).includes(r))||U.some(x=>G.every(([p,r])=>(r+x)%p!==0)))throw Error('cover');
const W=w.reduce((s,x)=>s+x,0);
const Wcap=ps.filter(p=>p>47&&p<=277).reduce((s,p)=>s+Math.max(...A(p).map(r=>R.reduce((t,x,i)=>t+((r+x)%p===0?w[i]:0),0))),0);
if(W-Wcap!==11)throw Error('dual bound');
let n=0n,M=1n;
for(const [p,r] of G){const q=BigInt(p);while(n%q!==BigInt(r))n+=M;M*=q;}
if(G.some(([p,r])=>Number(n%BigInt(p))!==r)||n>=M)throw Error('CRT');
const reflect=G.map(([p,r])=>[p,plus(-H-r,p)]);
if(z.some(x=>reflect.some(([p,r])=>(r+H-x)%p===0))||U.some(x=>reflect.every(([p,r])=>(r+H-x)%p!==0)))throw Error('reflection');
return {cut,W,Wcap,n:String(n),M:String(M),primes:ps.length};
})());
```

## Novelty ledger

- [Staircase address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): keep the omitted-site address and the marked primality check separate; the guard solves only the former.
- [July fractional covering in the eternal-inhabitant check](https://github.com/eliottcassidy2000/math/commit/b5d5882439a3dbae84f38c1771bf56b8edce2b53): borrow a weighted deficit certificate rather than independently counting the largest residue footprints.
- [June three-distance sector cap and missing strict slack](https://github.com/eliottcassidy2000/math/commit/c32e6a7377a8b55aad5cd7c1928cc2f56e024b25): do not equate a zero-slack bound with feasibility. Here strict slack is 11 in the integer witness.
- [Shared Pell periods and prime-packing CRT](https://github.com/eliottcassidy2000/math/commit/fe3dfecd3f58e12cfb340e40a8786c16f7454712): keep the actual congruence assignments as well as their count, so the certificate supplies a progression and can be reflected directly.
