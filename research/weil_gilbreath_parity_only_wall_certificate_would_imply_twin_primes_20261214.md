# An arbitrarily late parity-only Gilbreath certificate would imply twin primes

The [fixed-origin parity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/e1767178b275cc4d9c3dcb62ac113a54f4539619/cards/marked-ray-escape/gilbreath-fixed-origin-parity-toll.md) says one bit per cell is sufficient to excise each fixed origin eventually. Here we ask about the **moving** origins. Replacing every sibling cost by that sibling's parity, even while keeping the exact top gap heights and minimizing over all paths, has an unexpected arithmetic burden.

Let p_0=3,p_1=5,… and g_i=(p_(i+1)−p_i)/2. For the apex of the first n half-gaps define B_n to be the maximum, over origins i and backward paths to them, of g_i minus the number of skipped **odd** sibling cells. This is a valid upper bound on the integer apex by [the exact cost formula](https://github.com/eliottcassidy2000/math/blob/21a89b44234d7a7cfd6bbd9c045760f2930643d5/research/weil_gilbreath_saturated_spine_distance_and_rib_bypass_20261214.md), since it discards part of the nonnegative toll. In particular it is the sharp upper value of this specified parity-cost recurrence, not of every possible argument that uses parity.

**Theorem.** If B_n≤1 on infinitely many prefixes, there are infinitely many twin primes. More generally, if B_n≤C infinitely often for an integer C, then some fixed odd half-gap g≤C+1 occurs infinitely often. For a subsequence with odd apex parity the stronger g≤C holds.

## A cheap odd origin always exists

In every binary XOR triangle containing an odd top bit, the apex has a path of parity cost at most one to an odd top origin. If it is odd, follow the unique odd parent at every step; the other parent is zero, giving the unique zero-cost path. If the apex is even, follow an even parent with an odd top bit in its support while both parents are even. Such a parent exists since the two supports cover the support of the child. The first pair of odd parents must be reached, since one cannot end at an even top site containing an odd bit. Take either odd parent, pay one, then follow its unique zero-cost path. Thus an odd origin is accessible for cost at most one, regardless of the apex parity. Actual prime half-gap prefixes contain an odd top site from g_1=1 onward.

## The cheap origin cannot remain in a fixed initial segment

We recall the argument for parity-only expiry to make the prime hypothesis explicit. Let b_i=g_i mod 2, and S be the forward shift. An eventually zero parity column from some depth t implies that the sequence (1+S)^t b is zero on the corresponding horizontal tail: the first nonzero would propagate to the column along its sole all-left route. Multiply by (1+S)^(P−t) for a power of two P≥max(1,t); this forces b_i=b_(i+P) eventually. The actual prime labels mod 4 would then have eventual period 2P, since two identical blocks of half-gap parity give net increment zero modulo four. This contradicts [Shiu's strings of congruent primes](https://academic.oup.com/jlms/article-abstract/61/2/359/870705): arbitrarily long strings in each odd class occur arbitrarily far out. An eventually periodic word with that property would have to be eventually both constant classes.

If a fixed origin reached arbitrarily deep cells for parity cost at most one, the finitely branching tree of its affordable paths would contain an infinite path. Its columns only decrease or stay and are nonnegative. Eventually the path stays in a fixed column, with only zero tolls after its possible single payment. The sibling one column to the right would then be an eventually zero parity column, impossible. This applies also to any fixed finite set of origins.

Choose a cheap odd origin at every arbitrarily late certified prefix. Its index escapes every fixed initial segment. Its positive odd height g satisfies g≤B_n+1 (or g≤B_n on odd apices). Boundedly many odd heights are available if B_n≤C, so one occurs infinitely often. At C=1 the only positive odd choice is g=1, exactly an adjacent prime pair of difference two. This is a barrier to the stated proof strategy, not an implication from Gilbreath itself to twin primes.

### The extra colors needed on the exact ray

At an odd apex its canonical parity ray skips only **even** siblings. If the ray starts at a gap g≥3, parity records no debt while the integer path must pay at least g−1 for a successful Gilbreath certificate. Thus the proposed meaningful color needs to distinguish at least some positive even siblings from zero. The [saturated-cost palette](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-saturated-sibling-distance.md) is one exact way to do that. The right-band finite integer proof and fixed-origin parity excision are compatible: the obstruction needs moving origins and parity-only charges all the way from the top, not a proof using an initial integer frontier.

The finite figure below checks only the one-bit routing lemma, independently of the arithmetic argument.

```js
let tested=0;
for(let n=1;n<=12;n++)for(let bits=1;bits<1<<n;bits++){
 const a=Array.from({length:n},(_,i)=>(bits>>i)&1);
 let row=a,dist=a.map(x=>x?0:Infinity),count=a.map(x=>x?1:0);
 while(row.length>1){
   const p=row;
   dist=dist.slice(1).map((d,i)=>Math.min(d+p[i],dist[i]+p[i+1]));
   count=count.slice(1).map((c,i)=>(p[i]?0:c)+(p[i+1]?0:count[i]));
   row=p.slice(1).map((v,i)=>v^p[i]);
 }
 if(dist[0]!==1-row[0]||(row[0]&&count[0]!==1))throw Error("cheap odd origin");
 tested++;
}
console.log(tested); // 8178
```

## Actual-prime parity-cost census

For the first 40,000 consecutive-prime prefixes starting at 3, the full parity-cost recurrence reduces the largest-gap bound on 39,994 prefixes; however, in 39,988 prefixes the relaxed apex is still above 1. The first such prefix ends at 31, where the relaxed value is 2 and the true normalized apex is 0. At the final prime 479,951 the values are relaxed 21, true normalized 1, and largest half-gap 56. Largest relaxed value in this finite census: 39. The parity bound is useful, but the discarded even costs matter already at the first small failure.

```js
function parityPrefix(N,Q=600000) {
const sieve=new Uint8Array(Q+1),P=[];
for(let p=2;p<=Q&&P.length<N+2;p++)if(!sieve[p]){P.push(p);for(let j=p*p;j<=Q;j+=p)sieve[j]=1;}
if(P.length<N+2)throw Error("size");
const b=new Uint8Array(N),h=new Int32Array(N),v=new Int32Array(N),orig=new Int32Array(N),originStats={};
let max=0,mx=0,nweak=0,first=null,last=null,dropAt=0,total=0;
for(let i=0;i<N;i++){
 let f=(P[i+2]-P[i+1])/2,p=f%2,u=f,o=i;
 max=Math.max(max,f);
 for(let j=0;j<i;j++){
   const left=h[j],lx=b[j],lo=orig[j], v0=v[j];
   h[j]=u;b[j]=p;orig[j]=o;v[j]=f;
   if(left-p>=u-lx){u=left-p;o=lo;}else{u-=lx;}
   p^=lx;f=Math.abs(f-v0);
 }
 h[i]=u;b[i]=p;orig[i]=o;v[i]=f;
 if(u<f||((u-f)&1))throw Error("bounds");
 if(u>1){nweak++;first??={i:i+1,prime:P[i+2],u,actual:f,origin:o};}
 if(u<max)dropAt++;
 mx=Math.max(mx,u);total+=u;
 last={i:i+1,prime:P[i+2],u,actual:f,max,origin:o,age:i-o};
}
return{N,nweak,first,last,dropAt,mx,mean:total/N};
}
console.log(parityPrefix(40000));
```
