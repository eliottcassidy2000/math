# Half of the leading diameter-eight witness bank survives the self-converse filter

2026-12-28. Follow-up to the [unique bad orbit / parity incidence classification](https://github.com/eliottcassidy2000/math/commit/5ea8a98ce32cebf168fd60655bc159afc76b8578) and [physical n=10 noninvolutory witness](https://github.com/eliottcassidy2000/each-problem/commit/74514174a6e311cfeff2a08c67deff7273f93260).

**Theorem.** In even order n=2m, choose uniformly labeled witness triples (T,e,π) satisfying πT=converse(T) xor e, conditional on π having one 8-cycle and all other cycles transpositions. Then, as m→∞,
\[
\Pr(T\text{ non-self-converse and }(T,e)\text{ has no involutory witness})
=\frac12+O(n^9\,2^{-m}).
\]
Consequently, under uniform labeled witness triples of *all* types,
\[
\Pr(T\text{ non-self-converse and }(T,e)\text{ has no involutory witness})
\sim 4(m-1)_3 2^{-3n+12}.
\]
This is a witness-incidence law only, not uniform distinct marked edges or tournament classes.

## 1. The four-cycle carrier filters out completely

In a distinguished 4-cycle 0123, the non-antipodal pair orbit alternates, so all arcs between the two parity pairs {0,2} and {1,3} point in the same direction. An outside vertex on a cycle of length 2s (s odd) is fixed by π^(2s), which swaps both parity pairs' endpoints and transports every defect-free cross arc unchanged. Thus each diameter is a two-vertex module in the whole tournament. Swapping the endpoints of the marked diameter performs exactly its physical flip. As πT is the converse of that edge-flipped tournament, T is self-converse. This holds regardless of the other allowed cycles. It eliminates the leading 4-cycle type and all of its extensions from the NS obstruction event.

## 2. Core/cross geometry for an eight-cycle

Fix π=(01234567) times t=(n−8)/2 outside transpositions and mark e={0,4}; all choices of π and antipodal mark are equivalent under relabeling. The internal unordered-pair orbits have cyclic distances 1,2,3,4; each gives one independent orientation bit. There are exactly 16 internal boards, equally likely.

Write E={0,2,4,6}, O={1,3,5,7}. For each outside transposition (a,b), the edges to E are constant at a, as are those to O: π² fixes a and cycles each parity class, with no defect anywhere in the cross arcs. At b the two orientation signs are the negatives of the opposite parity-class signs at a. The two choices at a are independent fair bits; all outside pair choices are independent. Between two outside transpositions there are two independent fair orbit bits (and the edge inside any one transposition is arbitrary).

## 3. With high probability the parity classes are intrinsic

For vertices x,y let d_T(x,y) be the number of third vertices z at which the out-arc indicators from x and y differ. This Hamming distance is invariant under isomorphism and global converse. For x,y in the same E or O class, d≤6 deterministically. For every other unordered pair, examine one representative from each outside transposition disjoint from {x,y}. There are at least t−2 representatives. Their comparison indicators are independent fair Bernoulli variables, by the following cases.

* Distinct core parities: the two independent signs at each representative are from the two cross-pair orbits.
* Core and outside vertex: comparison uses independent core-cross and outside-cross bits.
* Outside vertices in different transpositions: their arcs to the third transposition belong to independent pair-orbit banks.
* Outside vertices in the same transposition: the two signs toward the representative are the two free orbit bits (one negated), again independent.

Across representative transpositions the orbit banks are disjoint. Hence for an unwanted pair
\[
\Pr(d\le7)\le 2^{-(t-2)}\sum_{j=0}^7\binom{t-2}{j}
\]
for t≥2, using the full comparison only to increase distance. By the union bound over O(n²) pairs the exceptional probability is O(n^9 2^{-m}).

On the good event, the graph joining vertices with d≤6 consists of two K4's (E and O) and isolated outside vertices. Flipping e can change d for any pair by at most one, and does not change the bound six for within-class pairs (all external contacts remain equal). Thus the same graph is obtained from T, its converse, and its converse with the mark flipped. Any isomorphism relevant to the genuine anti or near-anti question must preserve the two classes as a set, and either preserve or exchange them.

## 4. Exact tiny internal check; no large tournament enumeration

Use one bit for the first lexicographic pair in each internal unordered-pair orbit. If ordered pair i<j maps to k<l (after sorting), write rev=1 if sorting reversed the endpoints. The bit at the new pair is the old bit XOR 1 XOR rev XOR [new pair=e]. This explicitly generates all 16 internal boards. Test all 2(4!)² permutations preserving or exchanging E,O. Table below uses integer bits b in increasing orbit order; counts in each tuple are (preserve, exchange).

| b | genuine anti | near-anti with defect e |
|---:|:---:|:---:|
|0|(0,1)|(0,1)|
|1|(0,0)|(0,1)|
|2|(0,1)|(0,1)|
|3|(0,0)|(0,1)|
|4|(0,0)|(0,1)|
|5|(0,1)|(0,1)|
|6|(0,0)|(0,1)|
|7|(0,1)|(0,1)|
|8|(0,1)|(0,1)|
|9|(0,0)|(0,1)|
|10|(0,1)|(0,1)|
|11|(0,0)|(0,1)|
|12|(0,0)|(0,1)|
|13|(0,1)|(0,1)|
|14|(0,0)|(0,1)|
|15|(0,1)|(0,1)|

The eight boards admitting a genuine anti all admit one exchanging E,O (indeed an involution). Such an anti extends to all outside vertices by applying the original π there: it swaps parity classes and all the outside pairs, which reverses the cross arcs by construction. Hence these boards always give SC tournaments, with no high-probability assumption needed.

On the good event the other eight boards have no genuine anti at all, since any global genuine anti would restrict to one of the tested internal permutations. Moreover ALL sixteen boards have no near-anti preserving E and O. A mark-fixing near-anti must preserve E (the marked endpoints are both in E), so no such global near-anti exists on the good event. By the previous parity theorem, there can then be no involutory witness. Thus exactly half the 8-cycle bank on the good event is genuinely NS and lacking the involution. Independence of the internal bits is not even needed to control the exceptional event; the unconditional internal half and the error bound suffice.

### Replay (JavaScript, exact bit arithmetic)

~~~js
const n=8,pi=Array.from({length:n},(_,i)=>(i+1)%n),pairs=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
const ix=new Map(pairs.map((p,i)=>[p.join(),i]));
const mark=ix.get("0,4"),orbs=[],seen=new Set();
function image(p,a,b){
  let x=p[a],y=p[b];
  return [ix.get([Math.min(x,y),Math.max(x,y)].join()),x>y?1:0];
}
for(let i=0;i<pairs.length;i++)if(!seen.has(i)){
  let o=[],j=i;
  while(!seen.has(j)){
    seen.add(j);
    let [k,rev]=image(pi,...pairs[j]);
    o.push([j,k,rev^1^(k===mark?1:0)]);j=k;
  }orbs.push(o);
}
function* perms(a){
  if(!a.length){yield [];return}
  for(let i=0;i<a.length;i++)
    for(let b of perms(a.filter((_,j)=>i!==j)))yield[a[i],...b];
}
let ps=[...perms([0,2,4,6])],qs=[...perms([1,3,5,7])];
for(let bits=0;bits<16;bits++){
  let T=0;
  orbs.forEach((o,i)=>{
    let v=bits>>i&1;
    for(let [j,k,d] of o){T|=v<<j;v^=d}
    if(v!==(bits>>i&1))throw "bad orbit";
  });
  let A=[0,0],B=[0,0];
  for(let p of ps)for(let q of qs)for(let swap=0;swap<2;swap++){
    let P=Array.from({length:8},(_,i)=>
      (i%2===swap?p:q)[Math.floor(i/2)]);
    for(let defect=0;defect<2;defect++){
      let ok=pairs.every(([a,b],j)=>{
        let [k,rev]=image(P,a,b);
        return ((T>>j^T>>k)&1)===(1^rev^(defect&&k===mark?1:0));
      });
      if(ok)(defect?B:A)[swap]++;
    }
  }
  console.log(bits,A,B);
}
~~~

This checks exactly 16 × 1152 × 2 permutations/conditions; all edge bits fit in 28 bits.

## 5. All-type asymptotic

All NS marks lacking an involutory witness in even order must be diameter types by the classification, and the 4-cycle filter excludes all distinguished length-four types. For distinguished length at least eight, use d=Σ(a_i−1) for even-cycle half-lengths a_i. The least admissible d=3 is uniquely (8,2^(m−4)), whose relative witness weight compared to (1²,2^(m−1)) is 8(m−1)_3 2^(−3n+12), by the prior exact formula.

The next possible defect is d=5. At fixed d, write s for total half-length of nonunit parts and k=s−d their number. The t_1=m−s unit parts contribute t_1(t_1−1)+2t_1 k to the pair-orbit count, and the remaining pair terms are O(d²). Thus c=m²−2md+O(d²), and fixed d=5 has exponentially smaller weight than d=3. For d≥7 the global bound c≤m(m−d) from the previous proof gives loss ≥md, beating the leading loss 6m−12 even after (2m)^(2d) multiplicity factors and at most 2^d patterns. The sum of all eligible nonleading weights is o(weight of length eight). The leading type's surviving fraction tends to one half, and the denominator is asymptotically the fixed-pair leader, proving the all-type result.

## Structural connection and limit

The [literal endpoint swap](https://github.com/eliottcassidy2000/math/commit/12de668a39b524d8a2a0d0459e35a5e166f94624) is decisive at length four. The [score-filtered anti detection](https://github.com/eliottcassidy2000/math/commit/22a9a9cf93ec32737b4744b1f841afbbfb091443) suggests recovering intrinsic blocks from comparison data rather than prescribing them. The [near-anti parity theorem](https://github.com/eliottcassidy2000/math/commit/5ea8a98ce32cebf168fd60655bc159afc76b8578) then reads missing involutions. This is a clean separation between raw diameter incidence, silent flips, and truly new non-self-converse marks; converting to a uniform class count would require the additional orbit/stabilizer distribution.
