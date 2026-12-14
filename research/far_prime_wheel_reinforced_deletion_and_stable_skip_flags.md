# Far-prime wheel deletions: reinforced counts, strongly Rayleigh flags

Fix an old wheel start and read m successive new gaps; suppose each of the k added primes exceeds the largest old span of m+k gaps. Let d_j count how many old sites were deleted in read gap j, conditional on the marked start surviving. The **full deletion-count vector** has this exact distributional sampler:

> Start with all d_j=0. At the step for prime p, add one to d_j with probability (1+d_j)/(p−1), or do nothing with the remaining probability.

Thus full counts follow a Pólya-type urn with a no-draw outcome. The already-known [ordinary occupancy model](https://github.com/eliottcassidy2000/math/commit/fb7b9eb9e3119499bb378d93079ca203d03789d2) is its projection onto skip flags: a currently empty gap gets hit with probability 1/(p−1), independent of the loads at the other gaps. The urn is a coupling of the laws at successive levels, not a claim that the j-th *physical* new gap grows monotonically when its predecessor is deleted. The [wheel-through-37 capacity atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/c704040f8e083d1cb954932e4213a2f87c6900a3) keeps exact local deletion data for a near-prime calculation; the present hypothesis rules out those short-prime residue collisions.

The occupied-gap flags are **strongly Rayleigh**. In particular the number of skipped gaps has the same law as a sum of independent, generally unequal Bernoulli variables, even though the labeled flags are dependent. The total number of deleted sites has no such representation in general. On the wheel modulo 6, with one read gap and added primes 11 and 13, its unnormalized pgf is 99+19z+2z², with discriminant −431. In the same example the single skip flag has pgf 99+21z. These results are about finite CRT lifts, not actual consecutive primes.

## Exact transition

For an ordered deletion vector with total d the unnormalized weight after a set of primes is
```
w(d)=sum_(j=0)^d (-1)^j binom(d,j) P(j),  P(j)=product_i (p_i−m−1−j).
```
This is the joint gap law from the source. When adding a new prime p, set A=p−m−1. Multiplying P(j) by A−j gives the new weight
```
w_new(d)=(A−d) w(d)+d w(d−1).
```
For a particular vector, the first term is the stay contribution, and the contributions from moving into its j-th coordinate sum to d times w(d−1), since they have coefficients d_j. Divide by the extra normalizer p−1. The far-span hypothesis guarantees these are probabilities: p−1 is at least m plus every reachable previous total. The recurrence starts at mass one on the all-zero vector, so it proves the sampler independently of the order of the new primes.

Let c_i=1/(p_i−1) and Y_j=1+d_j. For nonnegative integers r_j, write (Y_j)^{overline r_j} for a rising factorial. An increment in j changes its factor by r_j/Y_j times itself. Consequently
```
E[ product_j (Y_j)^{overline r_j} ]
 = (product_j r_j!) product_i(1+c_i sum_j r_j).
```
For distinct gaps i,j this gives Cov(d_i,d_j)=product_l(1+2c_l)−product_l(1+c_l)^2, strictly negative whenever there is a new prime. Conditioning any t specified gaps to stay empty simply replaces p_i−1 by p_i−1−t in the same reinforced process on the other m−t gaps: the conditional chance of avoiding those t gaps at each step is the state-independent 1−t c_i.

## Why the skip rank is real-rooted

If K counts occupied gaps, the next prime increases it with probability c(m−K). Its pgf F changes to
```
G(z)=(1−mc+mc z)F(z)+c z(1−z)F'(z).
```
Inductively F has d=min(m, number of primes processed) simple negative roots. At every negative root r, G(r) has sign opposite to F'(r). Together with G(0)>0 this produces an interlacing root between every pair and one between the last root and zero. If d<m, the positive top coefficient c(m−d) times the old top coefficient gives one additional root to the far left. If d=m, the d already located roots exhaust the degree. The constant base case is immediate since 0<mc<1. A normalized pgf with these roots factors into Bernoulli pgfs. Because the labeled law is exchangeable, its symmetric multiaffine polarization is real stable by [Borcea, Brändén and Liggett, Theorem 3.8](https://www.ams.org/jams/2009-22-02/S0894-0347-08-00618-8/S0894-0347-08-00618-8.pdf); Theorem 4.9 gives negative association after conditioning and external fields. This is a statement about the **flags**, not the raw count pgf.

## Exact replay

Compare the reinforced vector and its occupancy projection to literal CRT lifts separately for every old start phase. Confirm the far condition from actual successive old gaps before each scan.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const key=a=>a.join(",");
function add(map,key,q){map.set(key,(map.get(key)??0)+q);}
function laws(m,ps){
 let urn=new Map([[key(Array(m).fill(0)),1]]), balls=new Map([[0,1]]);
 for(const p of ps){
  const U=new Map(),B=new Map();
  for(const [w,f] of urn){const d=w.split(",").map(Number);
   add(U,w,f*(p-1-m-d.reduce((a,b)=>a+b,0)));
   for(let i=0;i<m;i++){const e=d.slice();e[i]++;add(U,key(e),f*e[i]);}
  }
  for(const [w,f] of balls){add(B,w,f*(p-1-m));for(let j=0;j<m;j++)add(B,w|(1<<j),f);}
  urn=U;balls=B;
 }
 return [urn,balls];
}
function crt(M,ps,m){
 const P=M*ps.reduce((a,b)=>a*b,1),unit=x=>gcd(x,M)===1,ok=x=>ps.every(p=>x%p!==0);
 const old=Array.from({length:M},(_,i)=>i).filter(unit), gaps=old.map((x,j)=>(old[(j+1)%old.length]+(j+1===old.length?M:0))-x);
 const L=Math.max(...gaps.map((_,j)=>Array.from({length:m+ps.length},(_,i)=>gaps[(i+j)%gaps.length]).reduce((a,b)=>a+b,0)));
 if(ps.some(p=>p<=L))throw Error('not far');
 const [urn,balls]=laws(m,ps),flags=new Map(),by=new Map();
 for(let x=0;x<P;x++)if(unit(x)&&ok(x)){
  const a=[];let y=x,d=0;while(a.length<m){do{y++;}while(!unit(y));if(ok(y)){a.push(d);d=0;}else d++;}
  const k=x%M;if(!by.has(k))by.set(k,new Map());if(!flags.has(k))flags.set(k,new Map());
  add(by.get(k),key(a),1);add(flags.get(k),a.reduce((n,v,j)=>n|(Number(v>0)<<j),0),1);
 }
 const eq=(a,b)=>a.size===b.size&&[...a].every(([w,c])=>b.get(w)===c);
 for(const [k,a] of by){if(!eq(a,urn)||!eq(flags.get(k),balls))throw Error("CRT mismatch "+k);}
 return [...by.values()].reduce((t,a)=>t+[...a.values()].reduce((s,n)=>s+n,0),0);
}
const args=[[6,[11,13],1],[6,[17,19,23],2],[30,[31,37,41],3],[30,[31,37],4]];
const checked=args.map(([M,ps,m])=>crt(M,ps,m));
if(String(checked)!=="240,12672,345600,8640")throw Error(checked);
const [w]=laws(1,[11,13]);if([0,1,2].map(x=>w.get(String(x))).join()!=="99,19,2")throw Error("counterexample");
```
