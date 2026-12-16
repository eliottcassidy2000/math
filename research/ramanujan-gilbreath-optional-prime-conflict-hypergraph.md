# Optional-prime conflict hypergraph for the Gilbreath shift packets

The [three shift-15 ten-prime packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) and the [independent proper-divisor audit](https://github.com/eliottcassidy2000/math/blob/c3c1c6f8735160bdfacb84f812e82a574803b027/research/gilbreath-shift-fifteen-two-prime-packets-independent-gap-audit.md) separate discovery from certification. The partial-wheel stage has a second exact use: determining what subsets of the still optional sites could be prime together according to local admissibility. At the [next admissible eleven-endpoint shift, 30](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md), some four-site conflicts are undetectable from **all** singleton, pair and triple admissibility tests. At shift 15 the first conflict not reducible to singletons and pairs has size five.

## Exact obstruction and replay

Use half-offsets: a mark at x signifies S+2x. For prescribed endpoints E and each odd p, write R_p for the classes missed by E mod p. A set X of added prime candidates violates local admissibility at p iff X meets every residue bucket in R_p. Thus at p the generating forbidden sets are precisely the transversal edges of the complete multipartite hypergraph on those buckets, with one vertex from each. The full hypergraph is the union over p, deleting edges that contain another. This preserves **all** locally admissible added-site patterns; it forgets the CRT address of each branch and all large-factor and primality information. Parity is automatic for odd S, and to check extensions of size k only primes p ≤ |E|+k matter. An obstruction at p forces an actual composite, not merely a zero mod p, whenever S>p.

For shift 15 there are 161 odd interior sites; 73 are individually forbidden, and among the rest there are 380 minimal pairs (mod 5). There are no minimal triples or quadruples. Mod 11 contributes 33,916 minimal five-site edges; mod 13 contributes 67,452 minimal six-site edges. For shift 30 there are 325 odd interior sites; 144 are individually forbidden, and among the rest there are 1,444 minimal pairs (mod 5). There are no minimal triples, but mod 11 contributes 60,344 minimal four-site edges and mod 13 contributes 425,491 minimal five-site edges. Singletons from 3 and 7 are counted by union. For the larger edges, there is only one generating prime at each indicated cardinality, so pruning by strictly smaller obstructions suffices.

Example at shift 30: X={9,12,15,21}. Its classes modulo 11 are exactly {1,4,9,10}, all four classes missing from the endpoints. Modulo 5 it misses class 3, and it avoids the singly forbidden classes 1 mod 3 and 3 mod 7. Any proper subset misses at least one of the four mod-11 classes, and all p≥13 fail to obstruct subsets of size ≤3 because p=13 misses five classes and p≥17 has more residues than the full mark count. At shift 15 an analogous five-site witness is {2,6,9,14,29}. This is a genuine failure of the candidate-pair graph, not a comparison of graph sizes. If the only question is whether a **particular** new candidate coexists locally with the old endpoints, the graph is not needed.

This turns the old [two-ended wheel's missing-residue test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-exact-terminal-cap-eighteen-two-ended-wheel.md) around: completion of the missing classes, formerly a way to rule out a whole parameter, is now the forbidden hyperedge on the optional sites. Compare the [October archive's depth counterexamples](https://github.com/eliottcassidy2000/math/blob/431c09b52e6a8ce36b3a73d9a23fe2b9a7e87551/05-knowledge/hypotheses/HYP-9336-gilbreath-depth-tracks-the-maximal-prime-gap.md) and [Odlyzko, §1](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf): the latter has an absorbing 0/2 segment after a verified leading one. Neither local admissibility nor these packets put the genuine prime sequence into such a segment globally.

### Exact optional patterns, conditional on the prime-tuples conjecture

There is also a converse with the correct hypothesis. For any fixed finite window of half-offsets, suppose the set Y of all sites desired to be prime is admissible. Assign a different fresh odd prime greater than the window span and |Y| to each unwanted odd-offset site, prescribing S so it divides that site. CRT combines the prescriptions, also fixing S odd. On the resulting progression the desired values are admissible affine forms: at the assigned primes none vanish, and at all other primes the progression coefficient is a unit and admissibility reduces to that of Y. The prime-tuples conjecture for these affine forms gives infinitely many starts with **exactly** that prime pattern in the window. Thus the independent sets of the conflict hypergraph are conditionally the exact prime patterns, not just a necessary filter. This neither proves an eleven-prime packet at shift 30 nor improves the global Gilbreath bound. One practical next test is whether the residual higher-order conflict counts predict the work of the actual prime scan better than survivor count alone.

```js
const T=[0,0,2,9,17,17,35,35,35,35,35];
const P=[3,5,7,11,13,17,19,23,29];
function audit(a,m,K){
 const E=T.slice(0,m).map((x,j)=>x+a*j);
 const A=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(x=>!E.includes(x));
 const missing=P.filter(p=>p<=m+K).map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>E.every(x=>x%p!==r))]);
 const out=[], examples={};
 for(const [p,R] of missing){
  if(R.length>K)continue;
  const B=R.map(r=>A.filter(x=>x%p===r));let n=0;
  function walk(S,i){
   if(i<B.length){for(const x of B[i])walk([...S,x],i+1);return;}
   if(missing.some(([q,Q])=>q!==p && Q.length<R.length && Q.every(r=>S.some(x=>x%q===r))))return;
   n++; examples[p]??=S;
  }
  walk([],0);out.push([p,R,n]);
 }
 return {out,examples};
}

const [a,b]=[audit(15,10,6),audit(30,11,5)];
if(a.out.map(x=>x[2]).join()!=="57,380,24,33916,67452" ||
   b.out.map(x=>x[2]).join()!=="112,1444,48,60344,425491") throw Error("census");
```
