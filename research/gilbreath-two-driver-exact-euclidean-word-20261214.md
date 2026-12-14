# The exact two-driver reset clock for Gilbreath seams

*Proved for the selectable-driver model, not for the prime-3 apex.* This builds on [Riemann's midpoint gcd test](https://github.com/eliottcassidy2000/math/blob/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03/research/gilbreath-sparse-driver-gcd-synchronization.md), the matched-seam sorting law (Kaczynski), Weil's cap theorem, Parmenides's adjacent alternating clock and Hadamard's fixed-word return test. Here the same word has to do all the merging on both parity rails for g=1; for general g it must erase everything except the folded residue. Cost is assigned to the actual letters, not just to effective folds.

## Exact lower bound and construction

For f_e(x)=|x−e| and positive integers a<B let g=gcd(a,B), and start from all integers 0,...,B. Any word in {a,B} preserves the equivalence classes tau_g(x)=min(r,2g−r), r=x mod 2g in [0,2g). It acts there by identity or by j→g−j, as each driver divided by g is even or odd. The minimum possible image thus has at least g+1 heights. In fact the unique shortest word takes **(a+B)/g−2** folds. If letters have arbitrary positive costs c_a,c_B, the same unique word still wins, at cost

    (B/g−1)c_a + (a/g−1)c_B.

In particular the two coefficients tell exactly how many times each letter occurs.

Proof by exact weighted Euclidean reduction. f_B is the reflection of the entire closed state interval and f_B² is identity. A cost-optimal word begins with a: a leading B only permutes the entire input. The first a sends [0,B] onto [0,M], M=max(a,B−a). Discarding double B's and a terminal B's (a terminal B is injective) leaves the rest parsed uniquely as blocks a or B,a. On the original state interval the latter is exactly f_(B−a); this is the equation f_a(f_B(x))=|x−(B−a)|. Both effective drivers preserve [0,M]. Therefore the optimal suffix is *exactly* the problem with alphabet {a,B−a}, costs c_a,c_B+c_a and ceiling M. If a=B−a, the first fold already reaches rank g+1. In general stop when the two drivers agree: the new input interval is [0,g] and needs no more folds. At every nonterminal step the sum of the current letter costs increases by the amount emitted. The cross-weight B c_a + a c_B is invariant under the update, even if the new drivers must exchange order. At equality the final sum of letter costs is (B c_a+a c_B)/g, so subtracting the initial sum gives the formula. The forced first fold, unique suffix block parsing, and induction give uniqueness, not just an upper bound. The actual optimal image is [0,g].

## More letters, and what ordering costs

For any nonempty finite positive alphabet E of maximum B and gcd g, the optimal rank still is g+1. The same folded-residue argument gives the lower bound. Select any a∈E below B; read it first. With M=max(a,B−a), keep each e≤M and replace each e>M by B−e, realizable as block B,e. Drop zero; include B−a as an allowed effective driver via B,a. Every effective driver lies in [0,M], the maximum is M, and the gcd is unchanged (using the pair a,B−a to recover B). Iterate to [0,g]. This is a simultaneous realization of the folded-residue quotient, not a guarantee about an imposed order. Absolute differences on the whole integer line, positive alphabet containing B: a run that includes one such word after all inputs enter [0,B] erases every difference except the folded residue, permanently. For any actual seam, different folded residues at the entrance prove non-merger whenever all subsequent drivers are multiples of g.

For a fixed alternating order the contrast is sharp. The return F=f_B∘f_a maps [0,B] after t whole periods onto [min(a,t(B−a)),B]. The top endpoint B is present because every such interval contains a, and the bottom endpoint is min(a,L+B−a) from an interval [L,B]. Its limiting rank is B−a+1; this attains the selectable rank iff B−a=g. In particular take a=1 and B≥3. The two words 1^(B−1) B^(B−1) and (1,B)^(B−1) have *identical* length, driver counts, total charge and gcd. The first reaches rank 2, the second rank B even under infinite repetitions. When B is the cap, a final physical b,b,0 with b=B does not rescue a defect: all three folds in that suffix compose to the identity inside [0,B]. Nothing here assumes the prime triangle realizes arbitrary optimal or arbitrarily repeated words.

## Three archive connections

- [Shi / parking regions](https://github.com/eliottcassidy2000/math/blob/832a7dd7a9b113296c52f0e4f2e5308783aadfdb/04-computation/permutohedron_deep_s20bf.py): record the two ordered block types rather than an unlabeled score or multiset. The membership boundaries are the folds where sign switches; there is no asserted region-count identity.
- [Billiard and the low-dimensional rational track](https://github.com/eliottcassidy2000/math/blob/832a7dd7a9b113296c52f0e4f2e5308783aadfdb/07-reflections/lrc-creative-reframes-s520.md): an interval reflection followed by a second fold replaces a driver by its complementary displacement. This is the exact step giving the Euclidean return, rather than a coverage heuristic.
- [Reversible golden carry certificates](https://github.com/eliottcassidy2000/math/blob/832a7dd7a9b113296c52f0e4f2e5308783aadfdb/05-knowledge/results/golden_digit_carry_20261003.md): the reduced driver is the readable value; its block expansion is the carry witness. The cross-weight proves that transport between the two registers preserves the physical read cost. No identification with golden digits is used.

## Standalone Node replay

3160 exact BFS minima, 4095 selectable alphabets, 16094 alternating intervals and 4416 weighted minima. Paste into Node or save as a script.

```js
const assert=x=>{if(!x)throw Error("failed")}, gcd=(a,b)=>b?gcd(b,a%b):a;
const fold=([l,u],e)=>[l<=e&&e<=u?0:Math.min(Math.abs(l-e),Math.abs(u-e)),Math.max(Math.abs(l-e),Math.abs(u-e))];
function optimal(a,b){if(a===b)return [];const c=b-a,p=optimal(Math.min(a,c),Math.max(a,c));return [a,...p.flatMap(e=>e===a?[a]:[b,a])];}
let pairs=0, alphabets=0, periodic=0, weighted=0;
for(let b=2;b<=80;b++)for(let a=1;a<b;a++){
 const g=gcd(a,b), w=optimal(a,b);
 for(let e of [a,b])assert(w.filter(x=>x===e).length===(e===a?b/g-1:a/g-1));
 assert(w.reduce(fold,[0,b]).join()==="0,"+g);
 const queue=[[0,b,0]], seen=new Set(["0,"+b]); let found;
 for(const [l,u,d] of queue){if(u-l===g){found=d;break;}for(const e of [a,b]){const z=fold([l,u],e),k=z.join();if(!seen.has(k)){seen.add(k);queue.push([...z,d+1]);}}}
 assert(found===w.length);pairs++;
 let z=[0,b];for(let t=1;t<=Math.ceil(a/(b-a))+1;t++){z=fold(fold(z,a),b);assert(z.join()===Math.min(a,t*(b-a))+","+b);periodic++;}
}
for(let b=1;b<=12;b++)for(let bits=0;bits<(1<<(b-1));bits++){
 const E=[...Array(b-1)].map((_,i)=>i+1).filter((_,i)=>bits>>i&1).concat(b),g=E.reduce(gcd),queue=[[0,b]],seen=new Set(["0,"+b]);let m=b;
 for(const z of queue){m=Math.min(m,z[1]-z[0]);for(const e of E){const v=fold(z,e),k=v.join();if(!seen.has(k)){seen.add(k);queue.push(v);}}}assert(m===g);alphabets++;
}
for(let b=2;b<=24;b++)for(let a=1;a<b;a++)for(let c=1;c<=4;c++)for(let d=1;d<=4;d++){
 const g=gcd(a,b), dist=new Map([["0,"+b,0]]),q=[[0,b,0]];let found;
 while(q.length){q.sort((x,y)=>y[2]-x[2]);const [l,u,s]=q.pop();if(s!==dist.get(l+","+u))continue;if(u-l===g){found=s;break;}for(const [e,p] of [[a,c],[b,d]]){const v=fold([l,u],e),k=v.join(),t=s+p;if(!dist.has(k)||dist.get(k)>t){dist.set(k,t);q.push([...v,t]);}}}
 assert(found===(b/g-1)*c+(a/g-1)*d);weighted++;
}
console.log({pairs,alphabets,periodic,weighted});
```
