# Third binary digit of the indexed dyadic path-block read

This continues [Shannon's first structural bit](https://github.com/eliottcassidy2000/math/commit/df4f11bbfd1d1dfaaeb66a068332f9bd35189277) and [second-bit packing calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797065939011709), alongside [Littlewood's all-packing parity rule](https://github.com/eliottcassidy2000/math/commit/7c4c92b1915b4d3a27650648f49993f7fdf21911).

Take m equal blocks of size b=2^r>=4. Let R=(F_T-F_transitive)/(2m!). Use **collections of vertex-disjoint odd directed cycles**. For each collection of k cycles, partition the marked cycles into t nonempty groups (unlabeled), each of total length at most b. A group's deficit is b minus its total length. Ignore t>m. The following are the weights of individual groupings in R mod 8; sum over all collections and groupings.

* **One cycle, one block.** Write u=m-1, d=b-length. The weight is q(u) multiplied by (1+4u) for each of d>=b/4 and d>=3b/4, and by (1+2u) if d>=b/2. Here q(u)=[1,1,3,7][u mod 4].
* **Two cycles, one block.** With u=m-1 and d the common deficit, the weight is 2q(u), multiplied by (1+2u) if d>=b/2.
* **Two cycles, two blocks.** Let a,c be the two odd deficits. The weight is 4 exactly when (a & c)=1 and both a,c are 1 mod 4. Otherwise zero.
* **Three cycles, one block.** Weight 4.
* **Three cycles, two blocks.** Weight 4 exactly when the deficit bit supports are disjoint.
* **Three cycles, three blocks** and **four or more cycles** contribute zero.

For b=8 the separate pair term is exactly 4 times the number of disjoint cycle pairs of length types (3,7),(7,7). The triple term is 4 times the number of disjoint collections of types (3,3,3),(3,3,7),(3,5,7). These are parity statements on grouping multiplicity: e.g. a (3,3,5) collection has two admissible groupings and cancels. For b=4, the entire formula simplifies to q(m-1)(1+4(m-1)) C_3 + 4 C_(3,3) mod 8, with unordered disjoint pairs in the second term. For m=1 the pair count at b=4 vanishes.

## Proof

[Grinberg and Stanley, equation (49) and the proof of Theorem 7.1](https://arxiv.org/html/2307.05569) expand the Hamilton-path count of a tournament as the sum of 2^k over collections of k vertex-disjoint nontrivial odd directed cycles, including k=0. Multiply the expansions for the induced blocks of each unordered partition of the vertices, then subtract the k=0 term and divide by 2.

Fix a grouping with t occupied blocks, deficits d_1,...,d_t, u=m-t, and D=sum d_i. Occupied blocks are distinguished by their marked cycles even when their deficits agree. The completion count is
```
M = (ub+D)! / ((b!)^u u! product_i d_i!)
  = Q_b(u) * multinomial(ub+D; ub,d_1,...,d_t),
Q_b(u) = (ub)! / ((b!)^u u!).
```
Its contribution is 2^(k-1) M. Legendre gives v_2(Q_b(u))=0. Strip out the odd factors O(n)=product of positive odd j<=n: Q_b(u)=product_(i=1..r) O(2^i u)/O(2^i)^u. Mod 8 only i=1 remains, since i=2 gives 3^u/3^u, and each full block of eight odd residues (four odd integers) contributes 1 for i>=3. The i=1 sequence in u is (1,1,3,7) of period four.

With one occupied block the multinomial is product_(j=1..d)(1+ub/j) in the 2-adic integers. Since d<b, mod 8 only j=b/4,b/2,3b/4 can contribute. For the last of these, 1+4u/3=1+4u mod 8. This proves the first two cases; the one-block coefficient for three cycles needs only the oddness.

For two separate cycles the multinomial must have exactly one binary carry to supply the coefficient 4 instead of zero. Both deficits are odd, so the carry starts at bit zero. It must stop at bit one, and no higher bits may overlap. This says precisely (a & c)=1 and a,c both 1 mod 4. Under these conditions a+c<b: their disjoint higher bits together with the single carry at bit zero occupy only places below b. Thus ub adds no new carry. With three cycles in two groups the coefficient needs *zero* carries, which is exactly disjoint deficit supports; these also ensure a+c<b. Three singleton groups force a carry at bit zero; four or more cycles already supply a factor 8 before counting fillers.

More generally, if o of the occupied blocks contain an odd number of marked cycles, then o deficits are odd; stripping away the even parts of the deficits and the term ub shows the completion has valuation at least o-s_2(o). Indeed, write each input as its units digit plus twice its higher part and apply subadditivity of binary digit sums. Thus an individual grouping can enter R mod 2^e only if k-1+o-s_2(o)<e. This is a selection rule, not an assertion that different surviving groupings cannot cancel.

## Factorial replay

This compares the individual weights directly to factorial counts at 1,697,856 parameter tuples, b=4 through 64 dyadic, m between 1 and 20 subject to mb<=1024, over all admissible odd cycle lengths and each grouping shape. It does not enumerate tournaments.

```js

const fact=[1n]; for (let j=1;j<=1024;j++) fact.push(fact.at(-1)*BigInt(j));
const pc = n => { let x=0; for(;n;n&=n-1)x++;return x; };
const M=(b,m,D)=>{const u=m-D.length, d=D.reduce((a,c)=>a+c,0);return fact[u*b+d]/(fact[b]**BigInt(u)*fact[u]*D.reduce((a,c)=>a*fact[c],1n));};
const q=u=>[1,1,3,7][u&3];
function w(b,m,g) {
  const t=g.length,u=m-t,k=g.reduce((a,c)=>a+c.length,0);
  if(t>m||k>3)return 0;
  const D=g.map(c=>b-c.reduce((a,v)=>a+v,0));
  if(D.some(d=>d<0))return 0;
  if(t===1){
    const d=D[0];
    let v=q(u);
    if(k===1){
      if(d>=b/4)v=v*(1+4*u)%8;
      if(d>=b/2)v=v*(1+2*u)%8;
      if(d>=3*b/4)v=v*(1+4*u)%8;
    }
    if(k===2&&d>=b/2)v=v*(1+2*u)%8;
    return (v<<(k-1))&7;
  }
  if(t===3) return 0;
  const [a,c]=D;
  if(k===2) {
    return (a&c)===1 && ((a|c)&2)===0 && ((a+c<b)||!(u&1)) ? 4 : 0;
  }
  return (a&c)===0 ? 4 : 0;
}
let checked=0;
for (const b of [4,8,16,32,64]){
  const O=Array.from({length:b/2-1},(_,i)=>2*i+3);
  for(let m=1;m<=Math.min(20,Math.floor(1024/b));m++)
    for(const a of O){
      const groups=[[[a]]];
      for(const c of O){
        groups.push([[a,c]],[[a],[c]]);
        for(const d of O) groups.push([[a,c,d]], [[a,c],[d]], [[a],[c],[d]]);
      }
      for(const g of groups){
        const k=g.flat().length, D=g.map(c=>b-c.reduce((x,v)=>x+v,0));
        const v=g.length<=m && D.every(d=>d>=0)?Number((M(b,m,D)*(1n<<BigInt(k-1)))%8n):0;
        if(w(b,m,g)!==v)throw Error(JSON.stringify({b,m,g,v,w:w(b,m,g)}));
        checked++;
      }
    }
}
console.log(checked);
```
