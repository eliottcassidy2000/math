# Compact CRT guards for the exceptional Gilbreath q=13 block

**Latest exact cap.** [Lagrange's subsequent replay](https://github.com/eliottcassidy2000/math/blob/36b5961dc14b57bd5e91604136ff086187d749c7/research/lagrange-gilbreath-q13-guard-exact-largest-prime-89.md) obtains cap 89 with 24 primes, excludes cap 83, and shows every prime through 89 is required at that cap. This supersedes both earlier brackets without establishing prime attainment.

**Parallel improvement.** [Gauss's independently verified certificate](https://github.com/eliottcassidy2000/math/blob/b40bbbf8858225a7424115f208a8987edcb61d7e/research/gauss-gilbreath-q13-small-explicit-consecutive-template-guard.md) reduces the bank to 26 primes at most 109 and excludes every cap through 79. Its current bracket is [83,109]. The certificate below is kept as an independent replay, not the best current guard.

[Neményi's exceptional first-blocker-5 word](https://github.com/eliottcassidy2000/math/blob/2b2f13385f5985dd4532395fd3a423e7f5a04227/research/nemenyi-gilbreath-five-unit-first-blocker-five-complete.md) has one maximal 15-gap template up to reversal. At q=13, its 16 marked prime offsets in the span [0,304] are 0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304. I specialized [Gauss's reusable-wheel guard construction](https://github.com/eliottcassidy2000/math/blob/3503a31c43e481888c23db9a93bea27bbe66a518/research/gauss-gilbreath-sparse-template-composite-crt-cost.md) to this actual template.

**Exact certificate.** Thirty prime congruences (including parity), with largest guard prime 113, suffice to make every unlisted position composite and leave every marked offset coprime to the modulus. A guard pair (p,r) says that offsets a≡r mod p are blocked, so the start n satisfies n≡−r mod p. The combined progression is
```
n ≡ 11413031184367745989870856306537347542937274653
  mod 31610054640417607788145206291543662493274686990.
```
The residue itself exceeds 113, so every nonnegative lift makes each covered position strictly larger than its guard. The 16 linear forms in the progression remain admissible. At the chosen primes their residues are nonzero by construction; elsewhere the slope is a unit and the original 16-offset admissibility transfers. **Dickson is still required to make all 16 marks simultaneously prime**; this verifies only the interloper guard, not an attained consecutive-prime record. It replaces one fresh prime for each of 289 unlisted offsets by a small shared bank.

**Lower bound in this guard model.** No certificate of this type can use only primes ≤73, even without charging the number of congruences. Since guards cannot hit any marked offset, parity and each of p=3,5,7 can be imposed without harm; at each of the latter primes there is just one available class. After those four there are 53 uncovered positions, all even. Exhausting the residue choices at primes 11–43 shows that their maximum joint coverage of these 53 is exactly 37. The next seven primes 47,53,59,61,67,71,73 each cover at most two of the 53. Their combined capacity is therefore at most 51 with the smaller primes. This proves that the least possible largest guard is between 79 and 113, not that 113 is minimal. The small search is optimized only by deleting contained choices at the *same* prime and pruning when the sum of remaining marginal capacities cannot beat the incumbent; both are exact. It finishes after 753 nodes.

This is a named common-witness calculation: a single prime cannot simultaneously select two different guard classes, even if each would be useful on its own. The choice-by-choice capacity and deterministic replay below keep that distinction.

```js
const marks=[0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304];
const holes=Array.from({length:153},(_,i)=>2*i).filter(x=>!marks.includes(x));
const primes=[...Array(350).keys()].filter(n=>n>2&&(()=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true})());
const all=(1n<<BigInt(holes.length))-1n;
const cv=primes.map(p=>{const used=new Set(marks.map(a=>a%p));const cc=[];
for(let r=0;r<p;r++)if(!used.has(r)){const ids=holes.map((a,i)=>a%p===r?i:-1).filter(i=>i>=0);if(ids.length)cc.push({p,r,ids,mask:ids.reduce((z,i)=>z|1n<<BigInt(i),0n)})}return cc});

const guards=[[2,1],[3,2],[5,2],[7,6],[11,10],[13,10],[17,4],[19,10],[23,16],[29,4],[31,26],[37,4],[41,29],[43,30],[47,37],[53,51],[59,20],[61,46],[67,33],[71,55],[73,21],[79,40],[83,18],[89,59],[97,59],[101,89],[103,93],[107,66],[109,95],[113,24]];
for(const a of marks)if(guards.some(([p,r])=>a%p===r))throw Error("protected offset hit");
for(let a=0;a<=304;a++)if(!marks.includes(a)&&!guards.some(([p,r])=>a%p===r))throw Error("missed offset");
let Q=1n,t=0n;for(const [p0,r0] of guards){let p=BigInt(p0),s=BigInt((p0-r0)%p0);while(t%p!==s)t+=Q;Q*=p}
if(Q!==31610054640417607788145206291543662493274686990n||t!==11413031184367745989870856306537347542937274653n)throw Error("CRT");
let live=all;for(let i=0;i<3;i++)live&=~cv[i][0].mask;
const bc=a=>{let n=0;for(;a;a&=a-1n)n++;return n};
if(bc(live)!==53)throw Error("53 left");
if(primes.filter(p=>p>=47&&p<=73).some(p=>cv[primes.indexOf(p)].some(a=>bc(a.mask&live)>2)))throw Error("later capacity");
const result=(()=>{
let H=all;for(let i=0;i<3;i++)H&=~cv[i][0].mask;
const cnt=a=>{let n=0;for(;a;a&=a-1n)n++;return n};
let sets=cv.slice(3,primes.indexOf(43)+1).map(x=>[...new Map(x.map(y=>[y.mask&H,y])).entries()].filter(([z])=>z).map(([mask,x])=>[mask,x.p,x.r]));
sets=sets.map(a=>a.filter(([x])=>!a.some(([y])=>x!==y&&(x&y)===x))).sort((a,b)=>a.length-b.length);
let best=0,win=[],seen=0,cur=[];
function dfs(i,I){
 seen++;
 let n=cnt(I),upper=n;const left=H&~I;
 for(let j=i;j<sets.length;j++){let max=0;for(const [x] of sets[j])max=Math.max(max,cnt(x&left));upper+=max}
 if(upper<=best)return;
 if(i===sets.length){best=n;win=cur.slice();return}
 const cs=sets[i].map(x=>[cnt(x[0]&left),x]).sort((a,b)=>b[0]-a[0]);
 for(const [m,[s,p,r]] of cs){cur.push([p,r]);dfs(i+1,I|s);cur.pop()}
}
dfs(0,0n);return {best,win,seen,lengths:sets.map(x=>x.length)};
})();
if(result.best!==37||result.seen!==753)throw Error("small-wheel union");

```
