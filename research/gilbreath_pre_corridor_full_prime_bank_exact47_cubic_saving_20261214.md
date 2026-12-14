# The full pre-corridor prime bank at 363589 needs exactly 47 anchors

The [pair-only bank](https://github.com/eliottcassidy2000/abstract-structures/blob/f6e015c505701aca7b51b3423926eca3f37ea913/cards/marked-ray-escape/gilbreath-pre-corridor-anchor-collision-matching.md) used 52 anchors. The [two-anchor result](https://github.com/eliottcassidy2000/math/blob/1ae57fc84a1c2e00a1dc5a1908410f01503a0149/research/hardy_gilbreath_exact_late_corridor_anchor_packing_20261214.md) covers only the three realized labels. Here we price the intermediate task exactly: cover **all 104 eligible primes** between 13 and √363611, with every anchor below P=363589 and no restriction to pair products.

Covering all eligible primes is equivalent to partitioning them into bins whose product is below P. To see necessity, assign each prime to one anchor containing it and discard any redundant factors. Sufficiency follows by taking the product of each bin. No distinct-prime incidence requirement remains because the anchor is smaller than every target in the corridor.

Split at P^(1/3), giving 90 large and 14 small primes. An anchor has at most two large primes. An anchor with two large primes takes at most one small; an anchor with one large takes at most two small; without a large it takes at most four small. Each asserted capacity follows by trying the smallest available factors in that category. Moreover **at most eight** anchors can have two large and one small: otherwise the product of any nine such anchors is at least the product of the smallest 18 large and nine small primes, which already exceeds P^9.

With 46 anchors, covering 90 large primes leaves only two large slots unused. Either that is two anchors with one large each, or one with none. In either case those anchors can take at most four small primes in total, and the double-large anchors can take at most eight more, below the required 14. With 45 anchors the obstruction is stronger. Thus 47 are necessary.

They suffice: make eight triple anchors

    (43,73,79), (41,83,103), (37,97,101), (31,89,131),
    (29,107,109), (23,113,137), (19,127,149), (17,139,151).

Make two small-only triples (47,53,59) and (61,67,71). Pair the remaining 74 large primes in 37 anchors. All products are below P, including the largest remaining pair 599·601. The replay constructs the exact packing and checks each capacity with integer arithmetic.

## A cubic-scale improvement for a large pre-corridor bank

For a fixed small-prime wheel and a corridor of width o(log P), let m be the count of eligible primes up to the square-root threshold and x=P^(1/3). The simple two-per-anchor estimate can be improved by at least (c/2+o(1))π(x) for any fixed c<3·2^(−4/3)−1/2≈0.69055. Select the smallest (c+o(1))x/log x eligible primes below x, in decreasing order. Pair them with the smallest consecutive pairs of eligible primes above x, in increasing order. At normalized position t=j log x/x, the three factors are asymptotically bounded above by x(c−t+o(1)), x(1+2t+o(1)), x(1+2t+o(1)), uniformly for 0≤t≤c, by the prime number theorem and its monotone inversion on bounded scaled intervals. The product fits when c<min_(t≥0)[t+(1+2t)^(−2)] = 3·2^(−4/3)−1/2. The strict margin absorbs the o(1) terms; near the endpoint a uniform additive o(x) quantile error suffices. Pair off the remaining primes. At most one eligible prime can lie above √P in such a short corridor, and if present reserve it as a singleton (an O(1) change).

Thus the optimum bank has size at most m/2−(c/2+o(1))π(x), whereas no anchor can hold three primes above x, giving the lower bound (m−π(x))/2 up to the fixed wheel constants. This does not identify the optimal second-order constant, cover an initially unknown hot mask with two anchors, or prove Gilbreath.

```js
const P=363589,Y=363611;
const proper=Array.from({length:Math.floor(Math.sqrt(Y))+1},(_,i)=>i).filter(n=>{if(n<=13)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;});
const A=proper.filter(p=>p*p*p<P),B=proper.filter(p=>p*p*p>=P);
function triples(t){
 const a=A.slice(0,t).reverse(), b=B.slice(0,2*t);
 const options=a.map(x=>{const p=[];for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)if(x*b[i]*b[j]<P)p.push([(1<<i)|(1<<j),[x,b[i],b[j]]]);return p;});
 const seen=new Set;
 function rec(i,m){if(i===t)return [];const key=i+":"+m;if(seen.has(key))return null;seen.add(key);
  for(const [u,t] of options[i])if(!(m&u)){const out=rec(i+1,m|u);if(out)return [t,...out];}
  return null;
 }
 return rec(0,0);
}
const g=triples(8);if(!g)throw Error("8");
const prod=a=>a.reduce((s,z)=>s*BigInt(z),1n);
if(prod(A.slice(0,9).concat(B.slice(0,18)))<BigInt(P)**9n)throw Error("9 not ruled out");
if(prod([B[0],...A.slice(0,3)])<BigInt(P)||prod(A.slice(0,5))<BigInt(P)||prod([...B.slice(0,2),...A.slice(0,2)])<BigInt(P))throw Error("capacity");
const left=B.slice(16),tail=[];for(let i=0;i<left.length;i+=2)tail.push(left.slice(i,i+2));
const groups=[...g,A.slice(8,11),A.slice(11),...tail];
if(groups.length!==47||groups.some(a=>prod(a)>=BigInt(P))||groups.flat().sort((a,b)=>a-b).join()!==proper.join())throw Error("verify");
console.log({proper:proper.length,large:B.length,small:A.length,products:groups.slice(0,10).map(a=>[a,Number(prod(a))]),anchors:groups.length});
```
