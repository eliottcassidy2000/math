# The fixed three-axis prime pentagon has sharp minimum two-hit completion period 360

22 December 2026. [Hadamard's three-axis prime-cover obstruction](https://github.com/eliottcassidy2000/math/blob/e8294eec9005c439c8db2b4188b3c5133773b07f/research/hadamard-eight-guard-cover-and-two-axis-perfect-graph.md) specifies five named guards. [Parmenides's 19-guard period-360 construction](https://github.com/eliottcassidy2000/math/blob/0e4c4bd61753ac90de1671f8acec133e3f831fc0/research/two-hit-prime-cover-period-360-induced-pentagon.md) completes them. We prove that 360 is the **smallest possible LCM period** of ANY distinct-prime two-hit completion of precisely that named pentagon. Both signs of the Sierpiński/Riesel convention are covered, and there is no bound on the allowed guard primes or number of guards. This is not a general minimum period over arbitrary pentagons nor a minimum guard-count result.

## Arithmetic certificate

Fix the five rows (p,d,r)=(5,4,0),(151,15,10),(13,12,1),(41,20,1),(7,3,0), where d=ord_p(2). The overall period L is divisible by 60. On a 60-period these rows leave exactly 22 holes. If a completion has multiplicity at most two, no new guard can touch ANY already double-covered phase. For each prospective order d|L define a capacity
 c_L(d)=max over r∈[0,d) of the number of hole phases i≡r mod d, subject to that class avoiding all already doubled phases (0 if none).
This is only an upper bound on how many fresh phases a guard can cover; we need not assume the independently maximizing choices are compatible.

Every allowable odd prime divides 2^L−1. A distinct prime can contribute only one phase class, so a necessary condition for a completion is
  22 L/60 <= sum_(p | 2^L−1, p not in the five seeds) c_L(ord_p(2)).
We upper-bound the RIGHT side without relying on full integer factorization, as follows.

Trial-divide by the complete sieve of primes <=2,000,000, remove every power, and record each detected prime's exact multiplicative order. For the residual x, run over d|L in increasing order. Remove all powers whose prime divisors divide 2^d−1 by repeated gcd and division, keeping their product Z_d. All prime divisors of Z_d have exact order d: smaller divisors of L have already been processed. All are >2,000,000. Hence their number of distinct primes is at most floor(log_(2000001) Z_d), computed by integer products (not floating point). This allows us to UNKNOWN-PRIME-RELAX the larger prime bank, not to exclude it. Every residual factor is removed by d=L.

Here are the exact upper capacity totals:

| L | required holes | upper fresh capacity | deficit |
|---:|---:|---:|---:|
| 60 | 22 | 7 | 15 |
| 120 | 44 | 31 | 13 |
| 180 | 66 | 65 | 1 |
| 240 | 88 | 86 | 2 |
| 300 | 110 | 59 | 51 |

The particularly close 180 and 240 cases demonstrate why simply restricting to a small prime bank was not sufficient. At 180 the residual order-90 product 18837001 contributes at most two holes and the order-180 product 29247661 at most one; even granting both misses one hole. At 240, after small-prime division the order-80 product 4278255361 contributes at most two; its order-120 companion 4562284561 at most two; and the order-240 product 18518800563924107521 has at most three distinct primes, each covering at most one hole. Even granting all seven extra fresh slots misses two holes. The verification uses only exact prime sieve, modular order and gcd: primality of the residual factors is NOT necessary.

No multiple of 60 below 360 is possible. The named period-360 completion from Parmenides independently passes every actual prime/order/CRT/phase check below, with 226 singles and 134 doubles, so the lower bound is sharp. This proves an exact period optimum even though the 19-guard count is still a witness rather than a proved minimum. The minimum Sierpiński/Riesel multiplier problems remain open.

## Further structural use

The two axes of the capacity bound are (i) local admissible class after the five fixed guards' double hits and (ii) the arithmetic inventory of possible primes. An unlabeled congruence cover can evade the second axis by inventing unlimited singleton colors; this proof explicitly counts the physical prime colors. This finite prime-budget test generalizes to any marked prime-cover core, any multiplicity cap, and any chosen period L; replace doubled phases by saturated ones and charge each unused prime once. It is directly useful as a cheap exact pruning rule in global searches.

A separate search over the 22-guard period-720 witness removed three guards and added two, then removed another, but the named 41-guard lost its private phase. Thus that 20-guard covering relaxation is NOT a shorter irredundant pentagon certificate. Enforcing private phases of all five seed guards throughout the search (monotone under adding guards) is crucial. Parmenides's 19-guard proof does meet that requirement.

## Three older mechanisms

* [July exact clearing-count formula THM-718](https://github.com/eliottcassidy2000/math/commit/dcf25889509123e597ae9d909d632ac0047f22cd) computes a complement of literal residue classes rather than treating it as a density heuristic. Here count remaining admissible hole slots.
* [June Lean six-disjoint-sector capacity core](https://github.com/eliottcassidy2000/math/blob/2d5a09cdb05b2940d90e8916307a88dd0a696285/04-computation/lean/TournamentH7/TournamentH7/LRCCoverBound.lean) injects named covered sectors into distinct allowed speeds. Here prime labels are a finite resource with nonuniform hole capacity.
* [June arc interaction graph S686](https://github.com/eliottcassidy2000/math/commit/51848cb9ce1bfb44bc1d5dac248d46ef8d0b4471) distinguishes a literal interaction support from its numerical Hessian. Here the fixed pentagon's actual doubled support, not just its edge count, determines the per-order capacity.

This is a complete exact theorem for the named subproblem and no claim that a numbered Erdős problem is solved.

## Exact replay (JavaScript)

```js
const N=2000000,sieve=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!sieve[p]){P.push(p);if(p*p<=N)for(let k=p*p;k<=N;k+=p)sieve[k]=1}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pow2(e,p){let a=2n,r=1n;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1}return r}
const base=[[5,4,0],[151,15,10],[13,12,1],[41,20,1],[7,3,0]];
function budget(L){
 let c=Array.from({length:L},(_,i)=>base.filter(([p,d,r])=>i%d===r).length),holes=c.filter(x=>!x).length;
 function maxfresh(d){let m=0;for(let r=0;r<d;r++){let count=0,valid=true;for(let i=r;i<L;i+=d){if(c[i]===2){valid=false;break}if(c[i]===0)count++}if(valid)m=Math.max(m,count)}return m}
 let x=(1n<<BigInt(L))-1n,known=[],unknown=[];
 for(let p of P){let b=BigInt(p);if(x%b!==0n)continue;while(x%b===0n)x/=b;if(base.some(u=>u[0]===p))continue;let d=1;while(L%d!==0||pow2(d,b)!==1n)d++;known.push([p,d,maxfresh(d)])}
 for(let d=1;d<=L;d++)if(L%d===0){let z=1n,g=gcd(x,(1n<<BigInt(d))-1n);if(g>1n){while(g>1n){x/=g;z*=g;g=gcd(x,(1n<<BigInt(d))-1n)}let power=BigInt(N+1),k=0;while(power<=z){k++;power*=BigInt(N+1)}unknown.push([d,k,maxfresh(d),String(z)])}}
 if(x!==1n)throw Error("unclassified");
 let cap=known.reduce((s,r)=>s+r[2],0)+unknown.reduce((s,r)=>s+r[1]*r[2],0);return {L,holes,cap,known,unknown}
}
let data=[60,120,180,240,300].map(budget);if(data.some(x=>x.cap>=x.holes))throw Error("lower bound");
console.log(data.map(({L,holes,cap})=>({L,holes,cap})));
const G=[[5,4,0],[151,15,10],[13,12,1],[41,20,1],[7,3,0],[17,8,2],[73,9,8],[19,18,5],[241,24,22],[37,36,11],[433,72,14],[61,60,31],[38737,72,38],[11,10,3],[1321,60,19],[54001,180,65],[331,30,7],[181,180,137],[23311,45,29]];
const S=923523389054686882232501259695881062718649n,R=404650195262790386446976575731625133463081n;
for (let [p,d,r] of G){let b=BigInt(p);if(!P.includes(p)||pow2(d,b)!==1n||Array.from({length:d-1},(_,i)=>i+1).some(j=>d%j===0&&pow2(j,b)===1n)||(S*pow2(r,b)+1n)%b||(R*pow2(r,b)-1n)%b)throw Error("invalid guard")}
let rows=Array.from({length:360},(_,i)=>G.map(([p,d,r],j)=>i%d===r?j:-1).filter(j=>j>=0));if(rows.some(a=>a.length<1||a.length>2)||G.some((_,j)=>!rows.some(a=>a.length===1&&a[0]===j)))throw Error("cover");
if(G.reduce((v,g)=>v*BigInt(g[1])/gcd(v,BigInt(g[1])),1n)!==360n)throw Error("period");
console.log({guards:G.length,singles:rows.filter(a=>a.length===1).length,doubles:rows.filter(a=>a.length===2).length});
```
