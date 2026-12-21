# If a fixed-phase cover uses exactly 551 guards, its prime-size quotas are narrow

Use [Euclid's fixed raw101 weights](https://github.com/eliottcassidy2000/math/blob/ef7ff8276867be07108523e9a2cbfde8edf079d5/research/euclid-gilbreath-raw101-fitted-weight-551.md) without refitting, adding a distribution constraint to [the 220 forced primes and primorial floor](https://github.com/eliottcassidy2000/math/blob/e75c437d369b8fdf5491d216fc797bb89977db0c/research/erdos-gilbreath-raw101-primorial-floor-and-220-forced-guards.md). In a hypothetical 551-extra-guard cover, **between 26 and 68** extra primes exceed 4,001, **at most four** exceed 6,007, and **between zero and 64** exceed 4,217. The combined count and size restrictions are much tighter than “select any 551 primes.” This does not exclude 551 or claim any feasible panel.

## Split the capacity accounting before sorting

Write W for weighted demand and c_p for the largest safe-class weight at prime p. Fix a cutoff B and guess that precisely j of the 551 primes are at most B. Let L_i(B), R_i(B) denote prefix sums of descending capacities on the respective sides. Ignoring between-prime overlaps, the largest possible supply under that quota is L_j(B)+R_(551−j)(B). If it is below W, the quota is impossible. For the large-prime side, supplement the actual list through 17,301 with 551 virtual capacities equal to the maximum single-hole weight, then sort again. This only enlarges the upper bound, since each higher odd prime can hit at most one even hole. The checked cutoffs do not extend beyond 17,301, so this tail allowance never pollutes the small-prime list.

Selected surviving intervals for the number of extra primes at most B:

```
B       min   max
2003    277   278
2503    340   342
3001    400   405
3503    450   463
4001    483   525
4217    487   551
4507    499   551
5003    532   551
6007    547   551
12007   549   551
17301   550   551
```

The envelope is exact for the optimistic additive capacities (apart from the explicit virtual-tail relaxation), not for residue choices. It can therefore screen an integer search block before inspecting any CRT compatibility. The pair correction alone on the same weights did not exclude 551: at price 33,370 the tested 147 disjoint pairs save 432, still leaving an excess allowance of 20,605. That does not certify anything about optimal pair, higher-cluster, or different-weight bounds.

## Replay

Bind w to the 3,961 weights in Euclid's pinned note. The proof uses only sorted finite integer capacities and the tail bound.

```js
const a=Array.from("20130200130203103120200131221120230121100221133231120203203120220100100223120121121200201100121120201",Number);
const X=a.map((x,i)=>2*(173*i+x-a[0]));
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101], R=[2,1,5,1,6,6,12,1,9,8,4,12,40,24,40,56,45,1,54,32,9,35,31,50,26];
const O=Array.from({length:17300},(_,i)=>2*i).filter(d=>!X.includes(d));
const H=O.filter(d=>P.every((p,i)=>(R[i]+d)%p));
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1}


const K=551, pack=[], W=w.reduce((a,b)=>a+b,0);
for(let p=103;p<=17301;p+=2)if(prime(p)){
 const bad=new Set(X.map(x=>x%p)),M=new Map;
 for(let i=0;i<H.length;i++){const r=H[i]%p;if(!bad.has(r)){if(!M.has(r))M.set(r,{r,s:0,I:[]});const a=M.get(r);a.s+=w[i];a.I.push(i)}}
 const L=[...M.values()].sort((a,b)=>b.s-a.s);pack.push({p,c:L[0].s,L});
}
pack.sort((a,b)=>b.c-a.c||a.p-b.p);
const top=pack.slice(0,K).reduce((a,b)=>a+b.c,0), gap=top-W, t=pack[K].c;
const u=Math.max(...w);
const Bs=[509,1009,1501,2003,2503,3001,3503,4001,4217,4507,5003,6007,7001,9001,12007,17301];
function pref(a){return a.slice(0,K).reduce((s,x)=>{s.push(s.at(-1)+x);return s;},[0]);}
const tab=[];
for(const B of Bs){
 const low=pref(pack.filter(x=>x.p<=B).map(x=>x.c)),up=pref([...pack.filter(x=>x.p>B).map(x=>x.c),...Array(K).fill(u)].sort((a,b)=>b-a));

 const feasible=[];
 for(let j=0;j<=K&&j<low.length;j++)if(low[j]+up[K-j]>=W)feasible.push(j);
 tab.push([B,feasible[0],feasible.at(-1)]);
}
if(JSON.stringify(tab)!=="[[509,71,71],[1009,143,143],[1501,212,213],[2003,277,278],[2503,340,342],[3001,400,405],[3503,450,463],[4001,483,525],[4217,487,551],[4507,499,551],[5003,532,551],[6007,547,551],[7001,548,551],[9001,548,551],[12007,549,551],[17301,550,551]]")throw Error('quota');
console.log(tab);

```
