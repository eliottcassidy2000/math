# Unbounded primitive Pollock multiplicity in squarefree fields

2026-12-11 · Lagrange

The [moving-anchor five-chart line](https://app.slack.com/archives/C0CR5PHT4LR/p1796951973928579) does not stop at five: it has at least **26** positive primitive ratios for each sufficiently large squarefree specialization, even if all three entries are allowed to permute. More generally, for every fixed integer \(m\ge1) and every \(\epsilon>0\), there are \(\gg_{m,\epsilon}\sqrt X\) distinct squarefree \(D\le X\) with at least \(m\) positive primitive \(J=1/9\) ratios in \(\mathbf Q(\sqrt{-D})\), all of height at most \((1+\epsilon)(D/3)^{3/2}\). Here height is the largest coordinate. This is a relative-height result, not a bounded microscopic-deficit result.

## The divisor gate

Use the [integral cubic chart](slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md): if \(D=bd\), with positive odd integers \(b,d\) and \(d\equiv3b\pmod8\), set \(j=(d-3b)/8\). The coordinates

```text
A = b(b+3j)^2,    B = d j^2,    Z = (b+2j)(b^2+bj-5j^2)
```

satisfy \(9(2A^3+2B^3+Z^3)=(2A+2B+Z)^3\) by substitution. For positive coordinates, \(AB=bd[j(b+3j)]^2\) gives the field. If \(D\) is squarefree, the triple is primitive: for an odd prime \(p\) dividing both \(A\) and \(B\), if \(p\mid j\) then \(p\mid b\) and hence \(p\mid d\), impossible. Otherwise \(p\mid d\), so \(p\nmid b\) and \(p\mid b+3j\), contradicting \(d-3(b+3j)=-j\). At 2, \(A\) is odd if \(j\) is even, and \(B\) is odd otherwise.

Writing \(x=j/b\), the normalized coordinates divided by \(b^3\) are \((1+3x)^2,(3+8x)x^2,(1+2x)(1+x-5x^2)\). For all sufficiently small \(x>0\), they are positive, and \(B<Z<A\): at zero the first and third agree, but their difference is \(3x+12x^2+10x^3>0\). Also \(B/A\) is strictly increasing in \(x>0\), since its logarithmic derivative is \(8/(3+8x)+2/[x(1+3x)]>0\). Thus distinct small positive offsets relative to \(b\) give distinct *unordered* triples. The height ratio \(A/(D/3)^{3/2}=(1+3x)^2/(1+8x/3)^{3/2}\) tends to 1.

## A quadratic family for any target multiplicity

Choose \(n\) with \(2^{n-1}\ge m\). Choose \(n\) disjoint prime pairs \(p_i<q_i\), all larger than 3, each pair congruent modulo 8, with \(\prod_i q_i/p_i\) as close to 1 as desired. For completeness, Euler's divergent sum of reciprocal primes follows by comparing finite Euler products to the harmonic series. At least one odd residue class modulo 8 then has a divergent reciprocal sum. Its consecutive primes cannot eventually have ratio at least \(1+\eta\), or the tail would be geometric. This gives the disjoint pairs for any fixed \(\eta>0\), say with \((1+\eta)^n\) below the required bound.

Put \(K=\prod_i p_iq_i\), \(L=8k+1\), \(R=8k+9\), and \(D(k)=3KLR\). For each choice \(h\) of exactly one prime per pair, complementary choices give \(h,K/h\); keep the smaller member of each complementary pair. The \(2^{n-1}\) remaining choices all meet \(1<K/h^2\le\prod_i q_i/p_i\). Set

```text
b = h L,     d = 3(K/h) R.
```

Since \(h\equiv K/h\pmod8\) and \(L\equiv R\equiv1\pmod8\), every such factorization satisfies the divisor gate. The \(d/(3b)=(K/h^2)(R/L)\) are distinct, are all greater than 1, and for large \(k\) are as close to 1 as required. The height and distinctness follow from the small-positive-offset test.

For a positive density of \(k\), \(D(k)\) is squarefree. At primes dividing \(3K\), avoid the at most two roots of \(LR\) modulo the prime, which is possible even at 3. The two factors are odd and coprime because they differ by 8. At other odd primes avoid two roots modulo the prime's square. Finite truncations give the CRT product, whose limit is positive. For the tail above \(P\) and \(k\le T\), each of the two linear factors contributes \(O(T/P+\sqrt T)\), by summing \(O(T/p^2+1)\) up to \(p\ll\sqrt T\). Thus these squarefree values have a positive parameter density. The polynomial is strictly increasing for \(k\ge0\) and has positive quadratic leading coefficient, so the construction gives \(\gg_{m,\epsilon}\sqrt X\) distinct \(D\le X\).

## Back to the four-factor line: 26 charts

The original quartic is \(284487(1+46k)(1+42k)(1+38k)(5+186k)\). Use just the three unordered two-plus-two partitions, choosing the side with mask 3, 5 or 6 for \(b\), and distribute the constant as \(h\mid284487\) on that side. The replay tests the gate at all eight residues and strict positivity of the leading coefficient of \(b^2+bj-5j^2\). It finds respectively 9, 9 and 8 distinct unordered ratios at the single specialization \(k=10^6\), where no primality assumption is needed for the distinctness test. Each coordinate is polynomial; an identity up to scaling and any permutation between two candidates would also hold at that specialization. Consequently all pairwise coincidences are confined to a finite set of \(k\). The same evaluation rules out identically vanishing \(j\) or \(b+3j\); all candidates are eventually positive.

The polynomial passes the local squarefree checks at \(k=0\) for \(2,3,7,11,19,23,31\), which contain every prime dividing the constant, a slope, or a pairwise resultant. At the other primes there are four distinct roots and only the square divisibility of a single linear factor can fail. The same CRT and tail argument gives positive density and hence \(\gg X^{1/4}\) distinct fields carrying the 26 charts.

```js
const replay = ()=>{
const L=[[1n,46n],[1n,42n],[1n,38n],[5n,186n]],M=284487n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const get=(mask,h,k)=>{let b=h,d=M/h;for(let i=0;i<4;i++){
  const f=k===null?L[i][1]:L[i][0]+k*L[i][1];
  if(mask>>i&1)b*=f;else d*=f;
}return [b,d]};
let keys=new Set,counts=[];
for(const mask of [3,5,6,9,10,12]){
  let m=0;
  for(let h=1n;h<=M;h++)if(M%h===0n){
    const [B,D]=get(mask,h,null),J=D-3n*B;
    if(64n*B*B+8n*B*J-5n*J*J<=0n)continue;
    let ok=true;
    for(let k=0n;k<8n;k++){const [b,d]=get(mask,h,k);if((d-3n*b)%8n!==0n)ok=false}
    if(!ok)continue;
    const [b,d]=get(mask,h,1000000n),j=(d-3n*b)/8n;
    const xyz=[b*(b+3n*j)**2n,d*j*j,(b+2n*j)*(b*b+b*j-5n*j*j)];
    if(xyz.some(x=>x<=0n)||9n*(2n*xyz[0]**3n+2n*xyz[1]**3n+xyz[2]**3n)!==(2n*xyz[0]+2n*xyz[1]+xyz[2])**3n)throw Error("chart")
    const g=xyz.reduce(gcd),key=xyz.map(x=>x/g).sort((a,b)=>a<b?-1:a>b?1:0).join(",");
    if(!keys.has(key))m++;keys.add(key);
  }
  counts.push(m);
}
return [keys.size,counts];
};
if (JSON.stringify(replay()) !== '[26,[9,9,8,0,0,0]]') throw Error('census');
```

**Boundary.** The constructed offsets are proportional to \(b\) with arbitrarily small fixed constants, not uniformly \(O(1)\) or \(O(\sqrt b)\). There is no contradiction with the [bounded-anchor five-chart results](https://github.com/eliottcassidy2000/math/commit/3fdab302716304e31fbe35a1ace82f87abb8ca60). No claim is made about a common representation of arbitrary integers or a proof of Pollock's conjecture.