# Cap-eleven Gilbreath 136-cell tape: exact 30 fresh guards, sharp cap 587

This extends the [136–139 all-admissible bracket](https://github.com/eliottcassidy2000/math/commit/dff5220c49693686e9427b17d3cf4b4a0e92de57) to adjacency certificates for its NEW 136-cell lower witness, as distinct from the [31-guard bank for the older 135-cell witness](https://github.com/eliottcassidy2000/math/commit/b5d92480ed2efe9433707d8f9f18493437e445cf).

Fix the explicitly displayed phases at odd primes <=139 below. They are obtained by processing primes in increasing order and selecting the missed residue that covers most still-uncovered unmarked half-offsets, breaking ties by smaller residue. There are 140 marks, half-span 969, 66 unmarked residual positions. The exact additional prime count is **30**. Among 30-bank solutions the exact smallest maximum prime is **587**; none exists through 577. With these fixed phases and cap 587, the minimum sum of fresh primes is 9256 and the minimum product is 37864777972611453391504232775504125673913659216559746787028921922353032391. The product-optimal solution also minimizes the sum. These are conditional adjacency height/cover results, not consecutive-prime occurrence or a solution of Gilbreath.

## Count lower bound and cap proof
All safe classes of primes >139 on the 66 residual slots have size at most four. There are 270 size-two, six size-three, and one size-four classes (primes up to 969; above that bound any class is a singleton). The large classes are:
```
[149,70,[70,219,666,964]]
[149,60,[507,805,954]]
[151,3,[154,456,607]]
[157,120,[120,277,591]]
[257,120,[120,634,891]]
[263,46,[46,309,835]]
[281,64,[64,345,907]]
```
The only size-four class shares prime 149 with a size-three class; the two triples at 157 and 257 overlap at 120. Any assigned disjoint packets from a rainbow bank can therefore gain at most six slots beyond two per guard (one quadruple gives two, at most four other triples give one each; without the quadruple at most five triples). Thus 29 primes cover at most 64, so at least 30 are needed. To cover exactly 66 with 30 guards, choose the quadruple, four triples, then 25 disjoint rainbow pairs. There are precisely two starting large-packet choices (choose one of the overlapping 157/257 triples). All remaining choices are pair subsets of any safe class, not only classes of exact size two, so overlap of unused coverage does not invalidate the certificate. Branch on an uncovered slot of minimum available pair count; memoize uncovered mask and used prime mask. The monotone objective makes smaller cumulative cost dominate at each state. Cap 577: 16 total recursive visits, two starts, no cover. Cap 587: 250 visits for product optimization, 246 for sum optimization, two starts. Monotonicity of feasibility gives sharpness since 587 is the next prime.

## Certificate
The fixed phases [prime, forbidden half-offset residue] are:
```
[[3,2],[5,3],[7,6],[11,3],[13,8],[17,8],[19,16],[23,4],[29,13],[31,7],[37,1],[41,1],[43,42],[47,15],[53,45],[59,24],[61,15],[67,37],[71,14],[73,35],[79,12],[83,42],[89,32],[97,7],[101,10],[103,97],[107,34],[109,38],[113,35],[127,4],[131,50],[137,29],[139,36]]
```
The fresh guard bank [prime, residue, assigned half-offset packet]:
```
[149,70,[70,219,666,964]]
[151,3,[154,456,607]]
[157,120,[120,277,591]]
[263,46,[46,309,835]]
[281,64,[64,345,907]]
[167,14,[682,849]]
[587,235,[235,822]]
[229,41,[270,499]]
[439,22,[22,900]]
[163,4,[330,819]]
[431,49,[49,480]]
[293,67,[67,360]]
[173,151,[324,670]]
[317,199,[199,516]]
[179,26,[205,742]]
[271,66,[66,337]]
[251,81,[81,834]]
[257,120,[634,891]]
[503,172,[172,675]]
[541,264,[264,805]]
[283,222,[222,505]]
[419,292,[292,711]]
[383,367,[367,750]]
[557,397,[397,954]]
[197,23,[220,417]]
[433,74,[507,940]]
[349,117,[117,466]]
[241,189,[189,430]]
[239,168,[646,885]]
[353,316,[316,669]]
```
All 66 residual slots are partitioned by the packets and all 30 primes are distinct. Force an odd start A with A≡−2q mod p for each listed small and fresh prime. CRT gives one residue class modulo the full multiplier 379202371899095282328490183614867991333675214702948343423166841154877288300772587412387491946652179898860456091720703675998218190. All 140 marked linear forms are admissible (the tape itself has a missed class at every p<=140; larger primes cannot be fully covered by 140 marks). For sufficiently large A in this class, every unmarked odd site is composite. Dickson's conjecture would produce infinitely many such consecutive-prime copies. No unconditional existence follows.

Compared with the older 135-cell witness, the count falls from 31 to 30 but the minimum cap rises from 419 to 587, so greater run length and count optimality need not reduce height. These comparisons fix different small-prime phases on the two tapes, not a global joint search over every choice of phases.

## Replay
```js
const gaps=[9,10,11,1,8,1,11,1,5,4,11,7,3,2,3,7,11,1,8,1,11,10,9,5,9,10,11,4,8,4,11,10,9,5,1,8,1,11,10,9,5,9,10,9,2,9,10,11,4,11,1,2,3,7,11,1,11,7,8,7,11,7,8,1,8,7,8,1,11,10,9,5,9,10,11,1,11,7,3,2,1,11,1,8,1,5,9,10,9,5,1,11,10,11,7,11,1,11,7,11,1,11,10,9,5,9,10,9,5,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8];
const off=[0];for(let g of gaps)off.push(off.at(-1)+g);
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q!==0);
const pr=Array.from({length:968},(_,i)=>i+2).filter(prime).filter(p=>p!==2);
const marks=new Set(off);
let rem=Array.from({length:970},(_,i)=>i).filter(i=>!marks.has(i)),fixed=[];
for(let p of pr.filter(p=>p<=139)){
 let safe=Array.from({length:p},(_,i)=>i).filter(i=>!off.some(x=>x%p===i));
 let best=safe.map(q=>[rem.filter(x=>x%p===q).length,q]).sort((a,b)=>b[0]-a[0]||a[1]-b[1])[0];
 fixed.push([p,best[1],best[0]]);rem=rem.filter(x=>x%p!==best[1]);
}
let classes=[];
for(let p of pr.filter(p=>p>139)){
 let bad=new Set(off.map(x=>x%p)),mp=new Map();
 for(let x of rem){let q=x%p;if(bad.has(q))continue;let a=mp.get(q)||[];a.push(x);mp.set(q,a)}
 for(let [q,l] of mp)if(l.length>=2)classes.push({p,q,l});
}
if(off.length!==140||off.at(-1)!==969||rem.length!==66||classes.filter(c=>c.l.length===4).length!==1||classes.filter(c=>c.l.length===3).length!==6)throw Error("input");
function solve(cap, mode="first"){const bit=i=>1n<<BigInt(i),pb=p=>bit(pr.indexOf(p)),full=(1n<<BigInt(rem.length))-1n;let qs=classes.filter(c=>c.p<=cap);let quad=qs.find(c=>c.l.length==4),ts=qs.filter(c=>c.l.length==3&&c.p!==149);if(!quad)return {cap,found:false};let pairs=Array.from({length:rem.length},()=>[]);for(let c of qs)for(let i=0;i<c.l.length;i++)for(let j=i+1;j<c.l.length;j++){let a=rem.indexOf(c.l[i]),b=rem.indexOf(c.l[j]);let item={p:c.p,q:c.q,l:[c.l[i],c.l[j]],m:bit(a)|bit(b),pb:pb(c.p)};pairs[a].push(item);pairs[b].push(item)};for(let p of pairs)p.sort((a,b)=>a.p-b.p);const mask=c=>c.l.reduce((v,x)=>v|bit(rem.indexOf(x)),0n);let best=null,sol=null,nodes=0,starts=0,cache=new Map();function dfs(m,used,bank,cost){nodes++;if(!m){if(best===null||cost<best){best=cost;sol=bank.slice()}return mode=="first"}if(best!==null&&cost>=best)return false;let key=m.toString(36)+"|"+used.toString(36);if(cache.has(key)&&cache.get(key)<=cost)return false;cache.set(key,cost);let opts=null;for(let i=0;i<rem.length;i++)if(m&bit(i)){let p=pairs[i].filter(c=>(c.m&m)===c.m&&!(c.pb&used));if(!p.length)return false;if(!opts||p.length<opts.length){opts=p;if(p.length===1)break}}for(let x of opts)if(dfs(m^x.m,used|x.pb,bank.concat([x]),cost*BigInt(x.p)))return true;return false}function choose(start,n,m,u,bank){if(!n){starts++;return dfs(m,u,bank,bank.reduce((p,x)=>p*BigInt(x.p),1n))}for(let j=start;j<ts.length;j++){let x=ts[j],p=pb(x.p),k=mask(x);if((m&k)!==k||u&p)continue;if(choose(j+1,n-1,m^k,u|p,bank.concat([x])))return true}return false}choose(0,4,full^mask(quad),pb(quad.p),[quad]);return {cap,nodes,starts,best:best?.toString(),sol:sol?.map(({p,q,l})=>({p,q,l})),found:!!sol}}
const low=solve(577,"opt"),hi=solve(587,"opt");
if(low.found||hi.best!=="37864777972611453391504232775504125673913659216559746787028921922353032391")throw Error("frontier");
console.log(low,hi);
// For the sum objective replace cost*BigInt(x.p) by cost+BigInt(x.p),
// and bank.reduce((p,x)=>p*BigInt(x.p),1n) by bank.reduce((p,x)=>p+BigInt(x.p),0n).
```

## Archive splices
[March base-42 Erdős–Straus reduction](https://github.com/eliottcassidy2000/math/commit/5aa765325308b3c7d286f775df12cdcf21f9f6ec) motivates retaining a split residue carrier rather than merely a count; [March 15=3·5 ramified CRT product](https://github.com/eliottcassidy2000/math/commit/eca69d305859831803f2d4f2dcb5e28674658281) motivates comparing the actual product charge with number of factors; [July quarter-fold CRT complement obstruction](https://github.com/eliottcassidy2000/math/commit/6cdf5d39e624856085c6185372f74a9196ff3825) distinguishes componentwise residue freedom from a joint covering budget. These are concrete computational analogies, not proofs transferred from the unrelated problems.

## Complete cap-587 bank enumeration and CRT union

Without any objective/memo pruning, the same search has 280 visits, and exactly 11 phase maps (deduplicate sorted prime/residue pairs at complete leaves). They use 39 distinct primes. Of 2047 nonempty subsets of maps, 304 have compatible shared phases. Their union, conditional on the fixed small phases, has exact density N/U, where U is the product of those 39 primes and N the inclusion-exclusion sum of U/product(union primes) over compatible subsets:
```
N=737232167065620364117158
U=4548416590242979190425712556447698378117387971160314409429740995039675102771730916188697333302703
```
This gives 6.137329720 times the density of the product-optimal single bank. The earliest positive odd CRT representative among the eleven banks is 6225241545190351246155153382969747598034992323688825862728670652936163227625645515687612122707579250946295296771456421664497129, attained at the product-optimal bank. Neither result asserts any of its marked positions are prime. Complete fresh phase maps:
```
[[149,70],[151,3],[157,120],[163,4],[167,14],[173,151],[179,26],[197,23],[229,41],[239,168],[251,81],[257,120],[263,46],[271,66],[277,189],[281,64],[283,222],[293,67],[313,117],[317,199],[353,316],[383,367],[419,292],[431,49],[433,74],[439,22],[503,172],[541,264],[557,397],[587,235]]
[[149,70],[151,3],[157,120],[163,4],[167,14],[173,151],[179,26],[197,23],[229,41],[239,168],[241,189],[251,81],[257,120],[263,46],[271,66],[281,64],[283,222],[293,67],[317,199],[349,117],[353,316],[383,367],[419,292],[431,49],[433,74],[439,22],[503,172],[541,264],[557,397],[587,235]]
[[149,70],[151,3],[157,120],[163,4],[167,14],[173,151],[179,26],[197,23],[229,41],[239,191],[251,81],[257,120],[263,46],[271,66],[281,64],[283,222],[293,67],[317,199],[349,117],[383,367],[419,292],[431,49],[433,74],[439,22],[457,189],[503,172],[541,264],[557,397],[569,316],[587,235]]
[[149,70],[151,3],[157,120],[163,4],[167,14],[173,151],[179,26],[191,125],[229,41],[239,168],[251,81],[257,120],[263,46],[271,66],[277,189],[281,64],[283,222],[293,67],[313,117],[317,199],[383,367],[419,292],[431,49],[439,22],[449,220],[503,172],[523,417],[541,264],[557,397],[587,235]]
[[149,70],[151,3],[157,120],[163,4],[167,14],[173,151],[179,26],[191,125],[229,41],[239,168],[241,189],[251,81],[257,120],[263,46],[271,66],[281,64],[283,222],[293,67],[317,199],[349,117],[383,367],[419,292],[431,49],[439,22],[449,220],[503,172],[523,417],[541,264],[557,397],[587,235]]
[[149,70],[151,3],[163,4],[167,14],[173,151],[179,26],[191,125],[197,23],[211,66],[229,41],[239,168],[241,189],[251,81],[257,120],[263,46],[271,127],[281,64],[283,222],[293,67],[317,199],[349,117],[383,367],[419,292],[431,49],[503,172],[541,264],[557,397],[563,337],[569,22],[587,235]]
[[149,70],[151,3],[163,4],[167,14],[173,151],[179,26],[191,125],[211,66],[229,41],[239,168],[241,189],[251,81],[257,120],[263,46],[281,64],[283,222],[293,67],[317,199],[349,117],[383,367],[419,292],[431,49],[449,220],[503,172],[523,417],[541,264],[557,397],[563,337],[569,22],[587,235]]
[[149,70],[151,3],[163,4],[167,14],[173,151],[179,26],[197,23],[211,66],[229,41],[239,168],[241,189],[251,81],[257,120],[263,46],[281,64],[283,222],[293,67],[317,199],[349,117],[353,316],[383,367],[419,292],[431,49],[433,74],[503,172],[541,264],[557,397],[563,337],[569,22],[587,235]]
[[149,70],[151,3],[163,4],[167,14],[173,151],[179,26],[191,125],[197,23],[211,66],[229,41],[239,168],[251,81],[257,120],[263,46],[271,127],[277,189],[281,64],[283,222],[293,67],[313,117],[317,199],[383,367],[419,292],[431,49],[503,172],[541,264],[557,397],[563,337],[569,22],[587,235]]
[[149,70],[151,3],[163,4],[167,14],[173,151],[179,26],[191,125],[211,66],[229,41],[239,168],[251,81],[257,120],[263,46],[277,189],[281,64],[283,222],[293,67],[313,117],[317,199],[383,367],[419,292],[431,49],[449,220],[503,172],[523,417],[541,264],[557,397],[563,337],[569,22],[587,235]]
[[149,70],[151,3],[163,4],[167,14],[173,151],[179,26],[197,23],[211,66],[229,41],[239,168],[251,81],[257,120],[263,46],[277,189],[281,64],[283,222],[293,67],[313,117],[317,199],[353,316],[383,367],[419,292],[431,49],[433,74],[503,172],[541,264],[557,397],[563,337],[569,22],[587,235]]
```
Replay: remove memo and objective pruning, collect sorted phase maps at successful leaves and return false to continue traversal. For each nonempty subset, merge phase maps by prime, discarding incompatible duplicate residues, and add (-1)^(subset size+1) U divided by product of the merged primes. For each CRT representative start (R,M)=(1,2); each phase (p,q) gives t=((-2q-R)*M^(-1) mod p) and update (R,M)=(R+Mt,Mp).
