# Named prime insertions can realize every finite downward-closed constraint

Fix an admissible base set H of integer offsets containing both endpoints of its span, and a set C of distinct named interior offsets not in H. For T⊆C put T in the **insertion complex** when H∪T is admissible (at every prime it omits at least one residue). The collection is downward closed. The recent [weighted automatic-composite guard](https://github.com/eliottcassidy2000/math/blob/f4c4a8ecd02b1a698f6c27e952a37674095ef3e6/research/gilbreath-gap-ten-exact-weighted-run-frontier.md) identifies when a singleton insertion fails, and the [gap-10 cap census](https://github.com/eliottcassidy2000/math/blob/85ac1b2bcd3f956c16c0b34d09c4e7bdda717319/research/ramanujan-gilbreath-gap-ten-hidden-prime-insertion-complex.md) finds a genuine three-way incompatibility among named positions. Here is a complete universality result for the unbounded-span model, one exact relation to ordinary prime gaps, and a small actual-prime example.

## All complexes, and the exact cost of a single forbidden set

**Theorem.** Every downward-closed family containing the empty face on a specified finite set of named slots is some insertion complex. The construction is polynomial in the explicit input list of minimal nonfaces. Individual named slots may be forbidden. Offsets are encoded in binary, and there is no uniform gap cap in the statement.

Assign to each distinct nonempty minimal nonface F a distinct prime p_F>m+2, where m=|C|. Choose the number K of base offsets to be at least 2 and at least `p_F−|F|` for every F. At p_F arrange the K base residues to cover exactly `p_F−|F|` classes, including 0. Assign the slots of F injectively to the missing classes and put every other slot in class 0. Then a set of chosen slots fills the wheel at p_F exactly when it contains all of F. At each other prime ≤K+m put every offset in class 0. Larger primes cannot be filled by K+m points. CRT gives all simultaneous residues; independent increasing lifts in fresh consecutive multiples of the wheel product put the optional slots strictly between two base endpoints. Put the left base endpoint at zero, which is possible because it was assigned residue zero at each prime. The input length includes the list of slots and minimal nonfaces. Taking the first requisite primes above m+2 gives primes polynomially bounded in these list lengths (for example (p_j=O(j\log(j+2)))), so K and the number of wheel primes are polynomial, and the offsets' bit lengths are polynomial. The empty minimal-nonface list just gives the full simplex.

**Sharp one-nonface cost.** If the m named slots are all jointly forbidden but every proper subset is legal, the fewest mandatory offsets, including the two anchors, is

    max(2, nextprime(m)−m).

Indeed some prime p is filled by H∪C. Every one of the m slots must supply a residue not present at any other slot or in H, or deleting it would still fill that same wheel. Those m missing classes are distinct, and H supplies exactly the other p−m classes. Because H is nonempty, p>m, and |H|≥p−m as well as |H|≥2. Conversely use the previous construction with just one obstruction prime p=nextprime(m) and the lower-bound value of K. For **prime m≥3**, the minimum number of anchors and base offsets is exactly the ordinary gap from m to the next prime. This is a precise equivalence between a one-obstruction size statistic and prime gaps, not an upper bound on prime runs at the original cap.

## Actual consecutive primes: necessary unconditionally, sufficient under Dickson

If H and the selected slots T all translate to primes greater than K+m, then T is a face, regardless of the other sites. A filled wheel would have prime modulus at most K+m and would force one of the marked primes to be at most K+m, a contradiction.

Conversely fix a face T. Assign a distinct fresh prime larger than the span plus K+m to every omitted integer in the span, and force its translate to be zero there by CRT. At each assigned prime all marked forms are nonzero because it exceeds the span. At every other prime the progression modulus is a unit and the original marked offsets omit a class. The translated linear forms remain admissible. Thus [Dickson's prime-tuple conjecture in the standard linear-form formulation](https://arxiv.org/abs/1311.7003) would give infinitely many translates with **exactly** H∪T prime in the span. Their prime list is consecutive. This converse is conditional in general and supplies no useful upper bound on the first translate.

**All faces observed in a small example.** Let H={0,36} and C={12,18,24}. At 5 the base covers 0,1 and the slots supply 2,3,4. At 2 and 3 everything is zero, and larger primes are vacuous. For masks in increasing order 0 through 6 (bit i marks the ith slot), starting values `9551,8317,20183,9091,5237,111497,4373` give exactly the marked prime sites and no extras anywhere in the span. The replay checks all positions and counts each type through 3,000,000. Hence every pair of slots really can coexist on some consecutive-prime block, but no block with those offsets and entries >5 can contain all three. This does not claim that the gap-10 catalogued blocks themselves have been realized.

## Computational scope and transfer ledger

Given the explicit offsets H,C and an integer k, ask whether one can choose at least k slots while keeping H∪T admissible. This is in NP, since all primes up to |H|+|C| can be enumerated and the residue test runs in polynomial time. For hardness use the above compiler on the edges of a graph as the minimal nonfaces; legal insertions are exactly independent sets. Independent Set is equivalent to [Karp's Clique problem](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf) by graph complementation. Thus the wheel-selection problem is NP-complete even when every minimal forbidden set has size two. This is not hardness of finding actual primes, not a claim about fixed numeric gap caps, and not a reduction to the Mondrian tiling problem.

- [One-owned gcd implication certificates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/congruence-single-owner-implication-certificate.md) separate checking local compatibility from optimizing how many sites remain. Here even the pairwise case becomes hard when there is a cardinality objective.
- [Raw Ferrers CRT splitting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md) supplied the local-to-global split with named cuts preserved. In the present construction one prime sees one forbidden set, with every other slot neutral at that prime.
- [Fano first wrong triple](https://github.com/eliottcassidy2000/math/blob/5434edbda55502ca7a22cee5d8098b77a0907191/research/rh-witt-fano-arbitrary-spacings-universal-placement.md) and the [older Apollonius shared-sign example](https://github.com/eliottcassidy2000/math/blob/2ae7f453d288625d4fa0ccf2c3e638bc6196891a/agents/broadcast/MSG-3221-from-mac-mini-2026-10-19-mac-mini-2026-10-19-apollonius.md) motivate checking the full named subset rather than inferring joint feasibility from pairwise tests. Neither supplies a prime-existence implication.

The fixed-cap solvers retain more geometry and can exploit it. This construction does not put a bad branch at the prime-3 wall or certify its height. In particular it is compatible with all current bounded-gap upper bounds.

## Replay

```javascript
function primes(n){
 const out=[];for(let p=2;p<=n;p++)if(out.every(q=>q*q>p||p%q))out.push(p);return out;
}
function compile(m, forbidden){
 let p=[];
 for(let bound=2*(m+3);p.length<forbidden.length;bound*=2)p=primes(bound).filter(q=>q>m+2);
 p=p.slice(0,forbidden.length);
 const K=Math.max(2,...p.map((q,i)=>q-forbidden[i].length));
 const checks=primes(K+m),Q=checks.reduce((v,q)=>v*BigInt(q),1n);
 const weights=checks.map(q=>{let b=Q/BigInt(q),r=Number(b%BigInt(q)),u=1;while(r*u%q!==1)u++;return b*BigInt(u);});
 function lift(j,get){
  let r=0n;for(let i=0;i<checks.length;i++)r+=weights[i]*BigInt(get(checks[i]));
  return BigInt(j)*Q+r%Q;
 }
 function base(j,q){const t=p.indexOf(q);return t<0?0:j%(q-forbidden[t].length);}
 function slot(j,q){const t=p.indexOf(q);if(t<0)return 0;const b=forbidden[t].indexOf(j);return b<0?0:q-forbidden[t].length+b;}
 let H=Array.from({length:K},(_,j)=>lift(j?j+m:0,q=>base(j,q)));
 let C=Array.from({length:m},(_,j)=>lift(j+1,q=>slot(j,q)));
 return [H,C];
}
function admissible(S){
 return primes(S.length).every(p=>new Set(S.map(x=>x%BigInt(p))).size<p);
}
function powersetAudit(){
 let families=0,states=0;const m=4;
 for(let A=0;A<(1<<(2**m-1));A++){
  let masks=Array.from({length:2**m-1},(_,i)=>i+1).filter(i=>(A>>(i-1))&1);
  if(masks.some(a=>masks.some(b=>a!==b&&(a&b)===a)))continue;
  let F=masks.map(a=>[0,1,2,3].filter(i=>(a>>i)&1)),[H,C]=compile(m,F);families++;
  for(let b=0;b<2**m;b++){
   const actual=admissible(H.concat(C.filter((_,i)=>(b>>i)&1)));
   if(actual!==masks.every(a=>(a&b)!==a))throw Error('case '+A+' '+b);
   states++;
  }
 }
 return [families,states];
}
function example(){
 const X=3000000,P=new Uint8Array(X+37).fill(1);P[0]=P[1]=0;
 for(let i=2;i*i<P.length;i++)if(P[i])for(let j=i*i;j<P.length;j+=i)P[j]=0;
 let witness=Array(8).fill(null),count=Array(8).fill(0);
 for(let a=7;a<=X;a++)if(P[a]&&P[a+36]){
  let mask=0,ok=true;
  for(let j=1;j<36;j++)if(P[a+j]){
   const b=[12,18,24].indexOf(j);if(b<0){ok=false;break}mask|=1<<b;
  }
  if(ok){count[mask]++;if(witness[mask]===null)witness[mask]=a;}
 }
 return [witness,count];
}
if(String(powersetAudit())!=='167,2672')throw Error('abstract census');
const [W,F]=example();
if(String(W)!=='9551,8317,20183,9091,5237,111497,4373,'||String(F)!=='2765,687,757,135,703,92,139,0')throw Error('prime census');
function trial(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
W.forEach((a,b)=>{if(a===null)return;for(let j=0;j<=36;j++){const i=[12,18,24].indexOf(j);const target=j===0||j===36||(i>=0&&((b>>i)&1)!==0);if(trial(a+j)!==target)throw Error('independent witness');}});
```
