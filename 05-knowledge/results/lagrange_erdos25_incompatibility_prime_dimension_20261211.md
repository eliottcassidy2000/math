# How many primes does a congruence incompatibility graph need?

**Finite representation theorem.** Given a finite simple graph G with an edge, the minimum number of distinct primes appearing across moduli of a CRT realization of G is exactly the minimum number of spanning co-trivially-perfect subgraphs of G whose edges cover E(G). This holds even with distinct positive moduli, without using private tag primes. Here a co-trivially-perfect graph means the complement of the ancestor comparability graph of some rooted forest; vertices of the spanning graph may be isolated. If G is triangle-free, the invariant reduces to its ordinary biclique edge-cover number. In particular an odd cycle C_(2k+1), k≥2, needs **k+1 primes**, and that many suffice. This is a finite structural result inspired by [Euler's private-prime construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796963790903229), not a density result for the infinite [Erdős #25 problem](https://www.erdosproblems.com/25).

## One prime is one rooted-forest coordinate

In one coordinate p, a residue modulo p^e is a word of length e, least significant digit first. A missing prime is the empty word. Two classes coexist in this coordinate iff one word is a prefix of the other. For any finite family the containment relation on distinct words is a rooted forest; for repeated copies of the same word, replace the word by a chain of repeat vertices, with its children attached below the chain. Thus the local compatible graph is an ancestor comparability graph. Its complement records the local clashes. The general CRT says two global classes clash iff at least one coordinate clashes. This proves the lower bound.

Conversely assign one prime p to each subgraph in a minimum cover and choose the representing rooted forest for its complement. Order all n vertices with ancestors first, and give rank r the unique word length Lr, where p^L≥n. Give the forest roots distinct initial L-digit words and pad them with zeroes to their lengths. For each sibling family append distinct L-digit suffixes to the parent word and then pad with zeroes to the child's prescribed length. Prefixes now agree exactly for ancestor-related vertices. The CRT realizes all coordinates together, and in any single coordinate all exponents are distinct, so the moduli cannot coincide. This requires neither a lower bound on the primes nor any number-theoretic existence assumption. It uses the standard rooted-forest description of [trivially perfect graphs](https://www.e-publicacoes.uerj.br/cadinf/article/download/70585/43772/249086#page=2), not a novel graph classification.

For completeness, a graph with no edges and at least two vertices requires one prime under the distinct-modulus constraint (nested zero classes), even though its cover number is zero. A single vertex can use modulus 1.

## Triangle-free simplification and an odd-cycle stress test

In one coordinate take two clashing words A,B. In the absence of triangles, every other word meets at least one of them (meeting means comparable by prefix). A word meeting both contains both corresponding residue balls and therefore meets every word; it is an isolated clash vertex. Words meeting A only form one independent side, because two such words clashing would form a triangle with B. Words meeting B only form the other independent side. Across the two sides a pair cannot meet, because one ball would then contain the other, hence meet both A and B. Thus the clash graph consists of one biclique plus isolated vertices. The reverse realization is immediate: place the two sides in different branches and all isolates on a shared ancestral chain. This proves the biclique assertion.

In C_(2k+1) for k≥2 there is no 4-cycle, so a biclique's edges form a star. Its star centers give a vertex cover, and the vertex cover number of that odd cycle is k+1. Conversely pick vertices with indices 0,2,…,2k and use one star coordinate for each. This is sharp even if arbitrary prime powers are allowed. The triangle is deliberately excluded: three disjoint words in one prime coordinate realize it.

## What is retained beyond the incompatibility graph?

For a subset S with no incompatibility edge, the marginal in coordinate p is the smallest compatible ball, so the density of the joint event is exactly
```
∏_(p) p^(−max_(i∈S) e_(p,i)).
```
This is generically not the product of the individual densities. Euler's exact weighted independence polynomial is recovered in the special case that two compatible classes never share a prime. Counting the number of prime coordinates and evaluating the density are therefore different tasks: compressing the former can change the latter. The formula applies to the finite classes independently of the activation convention.

## Exact replay

The following constructs each odd cycle from 5 through 25 using only its optimal prime count. It CRT-glues the literal integer residues and checks all 1,375 pairs by gcd.
```javascript
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function inv(a,m){let s=0n,t=1n,b=m;while(a){const q=b/a;[b,a]=[a,b%a];[s,t]=[t,s-q*t];}if(b!==1n)throw Error("inverse");return (s%m+m)%m;}
function getPrimes(k){const z=[];for(let p=2;z.length<k;p++){if(z.every(q=>p%q))z.push(p);}return z.map(BigInt);}
let checks=0;
for(let n=5;n<=25;n+=2){
 const cover=Array.from({length:(n+1)/2},(_,j)=>2*j),p=getPrimes(cover.length);
 const rows=Array.from({length:n},()=>[0n,1n]);
 for(let j=0;j<cover.length;j++){
  const v=cover[j],isLeaf=i=>i===(v+1)%n||i===(v-1+n)%n;
  const ord=Array.from({length:n},(_,i)=>i).sort((a,b)=>Number(a===v||isLeaf(a))-Number(b===v||isLeaf(b)));
  for(let r=0;r<n;r++){
   const i=ord[r],m=p[j]**BigInt(r+1),a=isLeaf(i)?p[j]**BigInt(n-3):0n;
   if(a>=m)throw Error("local encoding");
   const [x,q]=rows[i],delta=(((a-x)*inv(q%m,m))%m+m)%m;
   rows[i]=[x+q*delta,q*m];
  }
 }
 if(new Set(rows.map(x=>x[1])).size!==n)throw Error("moduli");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   if((((rows[i][0]-rows[j][0])%gcd(rows[i][1],rows[j][1]))!==0n)!==(j-i===1||j-i===n-1))throw Error([n,i,j]);
   checks++;
 }
}
console.log(checks);
```

## Archive bridges

* [Fixed-core CRT observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796963843716899): conditioning on all the core digits deletes their clash coordinates rather than making their weights multiplicative before conditioning.
* [Paired Rule 30 pivots](https://github.com/eliottcassidy2000/math/commit/73962d85be16425c707cd3bfefca14e160dca9cb): there a joint two-tick gate beats one coordinate per edit; here one shared prefix coordinate can cover a whole star. Both require checking that the compression preserves the exact forbidden pairs.
* [Prime-packet contact obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796963858589879): it is an arithmetic constraint on an oriented graph of primes. Here primes instead serve as coordinates defining edges on classes. These two edges are not interchangeable.
