# Prime parity does not admit a finite-state digit model

**Unconditional theorem.** Start with the odd primes p_0=3,p_1=5,… and half-gaps h_i=(p_(i+1)−p_i)/2. The rooted parity sequence
```
A_r = (D^r h)_0 mod 2
```
is **not 2-automatic** (it cannot be output by a fixed finite automaton reading the binary digits of r). The prime residue tape (p_i mod q) is not automatic in *any* integer base for any q with at least two reduced classes. The half-gap parity tape is likewise not automatic in any base. The actual statement of Gilbreath is compatible with all these obstructions: the rooted values may always be binary without their sequence being automatic.

## Residue runs versus proportional-window balance

Take any nonempty proper set of reduced residue classes mod q, and mark membership along the primes. [Shiu's theorem](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/strings-of-congruent-primes/72849BC6261272AEC21BBEA94E2CAFBE) gives arbitrarily long constant strings. On the other hand the [prime number theorem for arithmetic progressions](https://personal.math.ubc.ca/~andrewr/pubs/EBPAP.pdf) gives a limiting frequency δ strictly between zero and one. Thus for every fixed u≥1 and base b≥2 the proportion in the index block [u b^m,(u+1)b^m) tends to δ, by subtracting the two prefix counts.

If the tape were b-automatic, a monochromatic run of unbounded length would contain aligned blocks of b^m indices with m unbounded. Each such block uses a fixed prefix in base b, and ranges over every length-m suffix. Pick one short nonzero prefix reaching the same automaton state. The whole suffix block gets the same output there. There are only finitely many representative prefixes, so a subsequence uses one fixed index u and produces arbitrarily large monochromatic proportional blocks [u b^m,(u+1)b^m), contradiction. This proof does not assume a lower bound on the frequency of Shiu strings.

For mod four, c_i=(p_i−1)/2 mod 2 satisfies h_i mod 2=c_i⊕c_(i+1). Finite-state digit sequences with binary outputs are closed under prefix XOR: the base-b kernel criterion shows this directly. Let V be the finite F₂-span of the kernel (all digit subsequences) of a putative automatic tape a, which is closed under base-b decimation. Decimating a prefix sum of a produces a prefix sum of the sum of the b residue subsequences, plus a sum of some of those subsequences. Hence prefix sums of elements of V plus elements of V form a finite stable collection. If half-gap parity were automatic, prefix XOR and the initial bit would recover automatic c, impossible.

Modulo two, A is exactly the Pascal transform Ta(r)=Σ_(j⊆r) a(j), where ⊆ is bit containment. The transform is an involution by counting intermediate subsets modulo two. Also Ta(2r)=T(a(2·))(r) and Ta(2r+1)=T(a(2·)+a(2·+1))(r). Thus it takes the finite linear span of an automatic tape's binary kernel into a finite stable collection. Automatic A would give automatic h parity by applying T again. The obstruction is specifically to an automatic **input-driven time tape**, not to using Rule 90 as the local update.

## A complementary live-supply bound across dyadic rows

At depth 2^j−1 the parity in column i telescopes to c_i⊕c_(i+2^j). On any block of 2^m consecutive odd primes, select the indexed pairs (i,i+2^j) with j unset in i relative to that block. Their live entries form the cut of the m-cube defined by c. If the smaller color class has size s, the total over those m named rows is at least s log₂(2^m/s), with equality possible at power-of-two sizes by a subcube. For completeness, splitting along one bit with counts a≤b gives the lower sum of the two smaller-cube boundaries plus b−a; the desired inequality follows from the binary entropy inequality H(a/(a+b))≥2a/(a+b) on [0,1/2] by concavity. With the actual residue balance this yields (1/2−o(1))2^m live entries in aggregate, so at least one of the selected rows contains (1/2−o(1))2^m/m. It does **not** guarantee that many hits on a specified right diagonal: a coloring depending on just one bit concentrates all the cut in one row.

For the first 65,536 odd primes through 821,647, the 16 named row counts are 18,825; 16,897; 16,579; 16,457; 16,415; 16,627; 16,483; 16,383; 16,611; 16,497; 16,345; 16,405; 16,345; 16,359; 16,215; 16,475. The observed near-uniformity across these rows is much stronger than the theorem. This connects the residue-flow picture to named Rule 90 live budgets without assuming any prime-randomness model.

```js
console.log((()=>{
const M=65536,F=new Uint8Array(823000),p=[];for(let q=2;q<F.length&&p.length<M;q++)if(!F[q]){if(q>2)p.push(q);for(let x=q*q;x<F.length;x+=q)F[x]=1}
function bank(offset,m){const N=2**m,c=p.slice(offset,offset+N).map(q=>(q>>1)&1),E=[];for(let j=1;j<N;j*=2){let n=0;for(let i=0;i<N;i++)if(!(i&j))n+=c[i]^c[i+j];E.push(n)}return [offset,m,p[offset],p[offset+N-1],c.reduce((a,b)=>a+b),E];}
return [bank(0,8),bank(0,12),bank(0,16),bank(32768,14),bank(49152,14)];
})());
```
