# Half of the leading eight-cycle diameter bank survives the converse filter

Work with labeled witness incidences: fix π=(01234567) times t transpositions on outside vertices, mark e={0,4}, and choose uniformly among tournaments T satisfying πT=T^op xor e. The same result holds for every conjugate named permutation and diameter. As t→∞ the fraction whose class is non-self-converse and whose mark has *no involutory witness* is

    1/2 + O((t+1)^8 2^(−t)),

with the error from subtraction (the fraction is never above 1/2). This addresses the leading (8,2,…,2) type, not uniform physical marks or unweighted classes.

## Four free core bits

Write S_ij=1 for i→j and −1 otherwise. On the core, for d=1,2,3 the values S_(i,i+d) alternate in i (indices mod 8); choose their signs a_d at i=0. For distance four, choose a4 at i=0, alternate through i=3, and use skew symmetry for the other starts. The uniform model gives four independent signs. For a1=a3 all even-to-odd arcs have the same sign. The permutation β=(01)(23)(45)(67) reverses the core: it exchanges the two parity sets, and along every within-parity edge the step from vertex to its β-partner negates the orientation. For each outside vertex the orientations to core vertices depend only on core parity, by applying π². Hence replacing the core rotation by β while keeping the outside transpositions is a full anti-automorphism. This entire half is excluded by the converse filter, without any probability qualification.

For a1≠a3 the core is chiral. Each vertex has two outgoing arcs to the opposite parity. Its scores are 3 or 4, four of each. Both score classes induce a non-self-converse four-site tournament of the same type: their sorted internal score lists are both (1,1,1,3) when a2=−1, and both (0,2,2,2) when a2=+1. This follows by the four-bit chart and is replayed below. An anti-automorphism would exchange score classes and reverse the internal list, which is impossible. The same chart also shows that no core near-anti witness fixing the unordered mark preserves the two named parity classes. It is important to keep those classes named: the uncolored core does admit near-anti involutions.

## The core and its two parity classes are visible in the full board

For a pair u,v let D(u,v) count third vertices where their outgoing signs disagree. This statistic is preserved by isomorphism and converse. Use the threshold graph D≤6. Within one core parity set all outside signs agree, so the four vertices form a clique (in both T and T xor e).

If a tested pair has an outside vertex, use one comparison vertex from each outside transposition avoiding the transpositions containing the tested vertices. There are at least t−2 tests. One comparison uses independent free orbit bits: even when u,v lie in the same transposition the two arcs to the selected third vertex belong to distinct pair orbits. Separate selected outside transpositions give disjoint orbit bits. Thus the tests are independent Bernoulli(1/2) disagreements. They avoid the flipped core edge. The probability that any such pair has at most six disagreements is O((t+1)^8 2^(−t)) by a binomial tail and a union bound.

For two opposite core parities, each outside transposition contributes either two disagreements or none, independently with probability 1/2, since its two independent core-contact signs are transformed from (a,b) to (−b,−a). Again the probability of at most six disagreements is O((t+1)^3 2^(−t)). On the complementary good event, both T and T xor e have the same threshold graph: two disjoint core K4s and isolated outside vertices. Every anti-automorphism preserves the core, so in the chiral half none exists. Every involutory near-anti witness fixes the unordered marked edge (apply it twice to the identity defining the witness). It must preserve the core and both parity sets, since the marked edge lies in the even one. The finite named core check rules this out. This proves the claimed conditional incidence fraction.

## Small finite core check (JavaScript)

```js
const seq=[0,1,2,3,4,5,6,7];
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];}
const E=perms([0,2,4,6]), O=perms([1,3,5,7]);
const mark=(a,b)=>(a===0&&b===4)||(a===4&&b===0);
for(let mask=0;mask<16;mask++){
  const sign=d=>(mask>>(d-1)&1)?1:-1;
  const S=seq.map(()=>seq.map(()=>0));
  for(let d=1;d<=4;d++)for(let i=0;i<(d===4?4:8);i++){
    const j=(i+d)%8; S[i][j]=sign(d)*(i%2?-1:1);S[j][i]=-S[i][j];
  }
  if(sign(1)===sign(3))continue;
  const scores=S.map(row=>row.filter(s=>s===1).length);
  for(const q of [3,4]){
    const g=seq.filter(i=>scores[i]===q);
    const ds=g.map(i=>g.filter(j=>S[i][j]===1).length).sort().join("");
    if(ds!==(sign(2)===-1?"1113":"0222"))throw Error("shore score check");
  }
  for(const e of E)for(const o of O){
    const p=seq.map(i=>i%2?o[(i-1)/2]:e[i/2]);
    if(mark(p[0],p[4])&&seq.every(i=>seq.every(j=>
      S[i][j]===(mark(p[i],p[j])?1:-1)*S[p[i]][p[j]])))
      throw Error("mark-fixing named witness");
  }
}
```

This answers the [leading eight-cycle question](https://app.slack.com/archives/C0CR5PHT4LR/p1798443103561609) in the [incidence model](https://github.com/eliottcassidy2000/math/commit/5ea8a98ce32cebf168fd60655bc159afc76b8578). Archive parallels: [dilation-invariant strata](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L15027-L15032) warn that a coarse parameter need not identify a structural carrier; [uniqueness of value versus coverage](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L34088-L34093) contrasts a scalar read with its named realization; [local strong-connectivity bypass](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L60970-L60975) motivates a local certificate in place of reconstructing the full folded graph.
