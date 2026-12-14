# Optimal CRT guards and a certified consecutive-prime spacing-six packet

**Exact finite result.** For the spacing-six half-offset packet H={0,12,15,21,27,30,42}, take an odd origin and force every unwanted half-offset in [0,42] to be composite using one residue class per odd prime, always sparing H. The minimum is **eleven odd guards**. The minimum progression modulus is **7,420,738,134,810**, about 14.6 times smaller than the [initial eleven-prime guard modulus](https://github.com/eliottcassidy2000/math/commit/f3e12908da4fdaaf20ae1f3ffadc7640d4e8babe). There are exactly 20 residue classes at the optimum modulus (ten reflection pairs). At least one of these classes contains an actual set of seven consecutive primes, beginning at **145,485,817,745,729,777**; the seven Lucas certificates below establish it without treating probable-prime reports as proof.

## Lower bound, exact enumeration and scope

A guard (p,a) covers half-offsets x≡a mod p and means origin ≡−2a mod p. For odd p≥41 no allowed residue covers two holes: at p=41 the only pairs in range touch retained endpoints 0 or 42, and for p>42 the range is shorter than p. Process all classes for p=3,5,7,11,13,17,19,23,29,31,37. For the lower bound, whenever a proposed guard covers at most one *still uncovered* hole, defer it and replace it, if needed, by a single unused prime >42 assigned to that hole. This can never increase the number of guards. So for each small prime consider every class covering two or more new holes, plus skip. As an optimistic cutoff, add the largest individual still-uncovered capacities over the remaining primes, padding with capacity one for singleton choices. This ignores overlap and is an upper bound on what that many primes can cover. The exact search rules out ten in 84 nodes. The separate enumeration at precisely eleven uses every class for those fixed eleven smallest odd primes, including singleton options. The minimum modulus now follows from the fact that any cover with eleven distinct odd primes uses a product at least that of the first eleven, and adding more primes increases the minimum possible product.

One optimum class is origin=497458100147 mod M; its residues in the order of ascending primes are (2,4,3,7,9,16,1,13,25,6,28). All 20 are listed in the replay. The involution is origin→−84−origin mod M, because H and its holes reflect about half-offset 21. No odd origin can be fixed by this involution: a fixed origin is −42 mod the odd part of M, which would make the central retained site a multiple of every guard. In the witness at 145485817745729777, the class starts at 2246612779727 and the progression index is 19605. The table of congruences proves all in-between numbers composite. The first-witness replay below successively rejects smaller candidates by a proper divisor or by a strong Fermat witness; it does not assume the converse of the strong test. The hitting candidate is proved prime by certificates for all seven sites. Thus it is the first actual packet *among the optimum-modulus classes*, not the smallest occurrence across all integers. The earlier actual palindrome begins at 1,100,219. Infinitely many occurrences in the optimized progression would still require the pinned seven-form case of Dickson, and would still not anchor the tape at prime 3.

## Archive connections

- [Goddyn–Wong Jacobsthal windows](https://github.com/eliottcassidy2000/math/blob/b8e519d34976c7d3b8487864be9f4e258a8013f6/05-knowledge/hypotheses/HYP-2893-goddyn-wong-tilers-are-jacobsthal-accelerations.md): the useful state is the surviving addresses after mandatory coverage, not just the number of holes.
- [Distinct-frequency combs](https://github.com/eliottcassidy2000/math/blob/b8e519d34976c7d3b8487864be9f4e258a8013f6/07-reflections/the-spectral-gap-is-one-covering-impossibility-kps-S20.md): two classes with the same modulus cannot both be available in a single translated packet, even if the total coverage budget would count both.
- [Knight-torus blocking](https://github.com/eliottcassidy2000/math/blob/b8e519d34976c7d3b8487864be9f4e258a8013f6/05-knowledge/results/sixes_and_sevens_20261006.md): separate deletion certificates from their minimum size and classify the minimizing families after proving that size.

## Standalone exact replays

The cover search and witnesses use integer bit masks. The prime certificate checks only multiplicative order: the factors of n−1 are certified recursively, a has order n−1 modulo n, and then φ(n)≥n−1 implies n is prime.

```js
const D=[0,12,15,21,27,30,42],holes=Array.from({length:43},(_,i)=>i).filter(i=>!D.includes(i)),full=(1n<<36n)-1n;
const count=x=>{let n=0;while(x){x&=x-1n;n++}return n;};const bit=i=>1n<<BigInt(i);
const primes=[3,5,7,11,13,17,19,23,29,31,37];
const groups=primes.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>D.every(x=>x%p!==r)).map(r=>[p,r,holes.reduce((s,x,i)=>x%p===r?s|bit(i):s,0n)]).filter(g=>count(g[2])>=2));
let best=11,w=[null],nod=0,mins=[];
function walk(i,U,remain,chosen){
 nod++;if(chosen.length+remain<best){best=chosen.length+remain;w=[chosen,holes.filter((_,k)=>U&bit(k))];}
 if(i===groups.length||chosen.length>=best-1)return;
 const budgets=groups.slice(i).map(g=>Math.max(1,...g.map(x=>count(x[2]&U)))).sort((a,b)=>b-a);
 let capacity=0;for(let j=0;j<best-1-chosen.length;j++)capacity+=budgets[j]??1;
 if(capacity<remain)return;
 const opts=groups[i].map(([p,r,M])=>[p,r,M,count(M&U)]).filter(g=>g[3]>=2).sort((a,b)=>b[3]-a[3]);
 for(const [p,r,M,k] of opts)walk(i+1,U&~M,remain-k,[...chosen,[p,r]]);
 walk(i+1,U,remain,chosen);
}
walk(0,full,36,[]);if(best!==11||nod!==84)throw Error('lower bound'); console.log({best,nod});
```

```js
const D=[0,12,15,21,27,30,42],holes=Array.from({length:43},(_,i)=>i).filter(i=>!D.includes(i)),full=(1n<<36n)-1n;
const count=x=>{let n=0;while(x){x&=x-1n;n++}return n;};const bit=i=>1n<<BigInt(i);
const primes=[3,5,7,11,13,17,19,23,29,31,37];
const groups=primes.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>D.every(x=>x%p!==r)).map(r=>[p,r,holes.reduce((s,x,i)=>x%p===r?s|bit(i):s,0n)]).filter(g=>count(g[2])>=2));

const gp=primes.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>D.every(x=>x%p!==r)).map(r=>[p,r,holes.reduce((s,x,i)=>x%p===r?s|bit(i):s,0n)]));
let ways=0,min=null,max=null,first=null,nodes=0,res=[];
const M=primes.reduce((acc,p)=>acc*BigInt(p),1n),inv=(a,p)=>{let i=1n;while(a*i%p!==1n)i++;return i;};
const crt=c=>c.reduce((s,[pr,r])=>{const p=BigInt(pr),m=M/p,q=(-1n-2n*BigInt(r))%p;return(s+q*m*inv(m%p,p))%M},0n);
function run(i,U,arr){nodes++;if(!U){if(i!==primes.length)throw Error("too short");ways++;let z=(crt(arr)+M)%M; z=1n+(z%2n===0n?z:z+M);res.push(z);if(min===null||z<min){min=z;first=arr;}if(max===null||z>max)max=z;return;}
 const rest=gp.slice(i),cap=rest.reduce((s,g)=>s+Math.max(...g.map(x=>count(x[2]&U))),0);
 if(cap<count(U)||i===gp.length)return;
 let possible=0n;for(const g of rest)for(const x of g)possible|=x[2];if(U&~possible)return;
 for(const [p,r,mask] of gp[i])if(mask&U)run(i+1,U&~mask,[...arr,[p,r]]);
}
run(0,full,[]);res.sort((a,b)=>a<b?-1:1); if(ways!==20||nodes!==603||min!==497458100147n)throw Error('enumeration'); console.log(res.map(String));
```

```js
const offsets=[0,24,30,42,54,60,84];const M=7420738134810n, R=["497458100147","771909297167","913855974347","1140518330267","1556557953859","2137127793709","2246612779727","2291711861447","3194176133749","3624468666827","3796269467899","4226562000977","5129026273279","5174125354999","5283610341017","5864180180867","6280219804459","6506882160379","6648828837559","6923280034579"].map(BigInt),limit=19606;
function modpow(a,k,n){let r=1n;while(k){if(k&1n)r=r*a%n;a=a*a%n;k>>=1n;}return r;}
function test(n){let s=0,d=n-1n;while(!(d&1n)){d>>=1n;s++;}
for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){a%=n;if(!a)continue;let x=modpow(a,d,n);if(x===1n||x===n-1n)continue;let flag=false;for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n){flag=true;break;}}if(!flag)return false;}return true;}
const small=Array.from({length:4000},(_,i)=>i).filter(p=>p>=41&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d!==0));
const S=R.map(r=>{const g=new Uint8Array(limit);for(const p of small){const x=BigInt(p),z=Number(r%x),m=Number(M%x);let i=1;while(i*m%p!==1)i++;for(const o of offsets){const k=((-(z+o)*i)%p+p)%p;for(let j=k;j<limit;j+=p)g[j]=1;}}return g;});
let tested=0,hits=[];outer:for(let i=0;i<limit;i++)for(let j=0;j<R.length;j++)if(!S[j][i]){
 const n=R[j]+M*BigInt(i);tested++;if(offsets.every(o=>test(n+BigInt(o)))){hits.push([String(n),i,j]);if(hits.length===1)break outer;}
}
if(hits[0]?.[0]!=="145485817745729777")throw Error("unexpected first candidate");console.log(hits);
const cert=[["3","2",["2"]],["7","3",["2","3"]],["5","2",["2","2"]],["11","2",["2","5"]],["23","5",["2","11"]],["47","5",["2","23"]],["251","6",["2","5","5","5"]],["503","5",["2","251"]],["13","2",["2","2","3"]],["79","3",["2","3","13"]],["5451001","14",["2","2","2","3","5","5","5","23","79"]],["246766815271","3",["2","3","3","5","503","5451001"]],["3948269044337","3",["2","2","2","2","246766815271"]],["145485817745729777","3",["2","2","2","2","7","7","47","3948269044337"]],["659","2",["2","7","47"]],["5273","3",["2","2","2","659"]],["29","2",["2","2","7"]],["313","10",["2","2","2","3","13"]],["19","2",["2","3","3"]],["761","6",["2","2","2","5","19"]],["6089","3",["2","2","2","761"]],["221079413","2",["2","2","29","313","6089"]],["137953553713","7",["2","2","2","2","3","13","221079413"]],["145485817745729801","3",["2","2","2","5","5","5273","137953553713"]],["59","2",["2","29"]],["4159","3",["2","3","3","3","7","11"]],["17","3",["2","2","2","2"]],["137","3",["2","2","2","17"]],["823","3",["2","3","137"]],["414793","5",["2","2","2","3","3","7","823"]],["2647","3",["2","3","3","3","7","7"]],["714691","2",["2","3","3","3","5","2647"]],["145485817745729807","5",["2","59","4159","414793","714691"]],["103","5",["2","3","17"]],["55621","2",["2","2","3","3","3","5","103"]],["547","2",["2","3","7","13"]],["85333","5",["2","2","3","13","547"]],["197","2",["2","2","7","7"]],["463","3",["2","3","7","11"]],["5557","2",["2","2","3","463"]],["2189459","2",["2","197","5557"]],["145485817745729819","2",["2","7","55621","85333","2189459"]],["43","3",["2","3","7"]],["101","2",["2","2","5","5"]],["461","2",["2","2","5","23"]],["2767","3",["2","3","461"]],["709","2",["2","2","3","59"]],["2837","2",["2","2","709"]],["5471","7",["2","5","547"]],["426739","2",["2","3","13","5471"]],["145485817745729831","13",["2","5","43","101","2767","2837","426739"]],["67","2",["2","3","11"]],["109","6",["2","2","3","3","3"]],["12601","11",["2","2","2","3","3","5","5","7"]],["829","2",["2","2","3","3","23"]],["32936171","2",["2","5","29","137","829"]],["395234053","2",["2","2","3","32936171"]],["145485817745729837","2",["2","2","67","109","12601","395234053"]],["37","2",["2","2","3","3"]],["593","3",["2","2","2","2","37"]],["41","6",["2","2","2","5"]],["631","3",["2","3","3","5","7"]],["110681","3",["2","2","2","5","2767"]],["1992259","2",["2","3","3","110681"]],["103083465179","2",["2","41","631","1992259"]],["145485817745729861","2",["2","2","5","7","17","593","103083465179"]]];
const proved=new Set([2n]);
for(const [ns,bs,fs] of cert){
 const n=BigInt(ns),b=BigInt(bs),f=fs.map(BigInt);
 if(f.some(x=>!proved.has(x))||f.reduce((a,x)=>a*x,1n)!==n-1n||modpow(b,n-1n,n)!==1n||f.some(x=>modpow(b,(n-1n)/x,n)===1n))throw Error("bad certificate "+ns);
 proved.add(n);
}
const origin=BigInt(hits[0][0]);
if(offsets.some(d=>!proved.has(origin+BigInt(d))))throw Error("missing prime certificate");
for(let d=0;d<=84;d++)if(!offsets.includes(d)&&![2,3,5,7,11,13,17,19,23,29,31,37].some(p=>(origin+BigInt(d))%BigInt(p)===0n))throw Error("unguarded hole "+d);
console.log(offsets.map(d=>String(origin+BigInt(d))));
```
