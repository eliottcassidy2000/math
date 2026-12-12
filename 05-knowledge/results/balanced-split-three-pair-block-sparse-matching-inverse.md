# Fewer distinct matching reads by grouping three pairs at a time

Given signed integer weights on unordered balanced splits of 2k named marks, a matching read is the sum of the weights it crosses. Its sharp precision for a named parity is k bits, as in the [triangle contraction](https://github.com/eliottcassidy2000/math/blob/d86972f0a56e2ce17832a4fcd44bd063921a13dd/research/balanced_split_matching_optimal_dyadic_triangle_recursion.md) and the [four-label Walsh switch inverse](https://github.com/eliottcassidy2000/math/blob/119656b7247d042227f4cb1580b99866bb0fd932/research/balanced_split_matching_integer_switch_inverse_sharp_all_orders.md).

At sharp precision there is a new upper bound on **distinct** query positions, with exponential base (6+5√2)^(1/3) < 1+√2. On six marks exactly six positions suffice and six are necessary, even for arbitrary modular decoders on integral weights. This does not improve the [optimal signed count with multiplicity](https://github.com/eliottcassidy2000/math/blob/531e38c42c044f2e71d6258508483a56a7ac9b4a/research/balanced_split_matching_pell_query_optimality.md): using a read twice as a coefficient still costs just one query position.

## The six-position seed

For a matching M let P_M=∏_(ab in M)(X_a+X_b). Slots at the two halves of an unordered split are equal. On {0,1,2,3,4,5}, target the split 012|345. The following integer combination equals 4(X₀X₁X₂+X₃X₄X₅):
```
weight   matching
 −1      01 25 34
 −1      02 14 35
 −1      03 12 45
 +2      03 14 25
 +1      04 15 23
 +1      05 13 24
```
The ten complementary slots verify this directly. Dividing the recovered value by 4 mod 8 gives the named parity. The sum of absolute coefficients is seven, but there are only six distinct reads.

For the lower bound let the matching-row span be taken over Z/8. A restricted list determines the target parity of arbitrary integral weights iff it spans 4e_target over Z/8. The reverse implication follows from the perfect additive-character pairing of (Z/8)^10: the row span is the annihilator of the common measurement kernel. Thus it covers arbitrary decoders, not only exact integer formulas. The exact replay below tests all 4,943 nonempty subsets of at most five of the 15 rows and rejects them all. Exactly six of the 5,005 six-row subsets work. This is for fixed query positions and signed integral histograms, not binary-only histograms or adaptive selection.

## How to repeat the seed without paying a factor of three per pair

Start with any cross-matching of the target split. For a block of its pairs define E and O to be the sums of its signed polynomials with an even and odd number of minus factors respectively, as in the Walsh inverse. For three pairs, E is precisely the polynomial in the six-position seed (4 times the two target halves). The odd O is a sum of **five** marked terms, each having one minus pair and two plus pairs: the three single-minus terms already have that form, and the triple-minus term is a difference of two such terms by switching its first two minus pairs.

Partition k=3t+s, 0≤s<3. Allocate full blocks of three plus the residual block. For the residual block take (number of E terms, number of marked O terms) to be (e_s,o_s)=(1,0),(1,1),(3,2), respectively. The two-pair E uses the all-plus term and the two terms of a switch. To form the global E, select an even number of odd blocks. Pair these odd blocks in any fixed fashion and use a four-label switch on the two marked minus pairs of each paired pair of blocks. The remaining pairs are already plus pairs on disjoint labels. The result is an exact integer combination of full matching reads for 2^(k−1) times the chosen weight.

Consequently the number of distinct query positions is at most
```
[ (6+5√2)^t (e_s+√2 o_s) + (6−5√2)^t (e_s−√2 o_s) ] / 2.
```
This counts expanded terms, so coincident full matchings can only reduce it. For k=3,4,5,6 the bounds are 6,16,38,86, versus 7,17,41,99 from treating each even sign subset separately. At the level of absolute coefficient multiplicity the three-pair even seed still costs seven, and 7+5√2=(1+√2)^3, consistent with the established Pell lower bound.

## Small exact replay

```js
const pop=x=>x.toString(2).replace(/0/g,"").length;
function match(a){
 if(!a.length)return [[]];
 return a.slice(1).flatMap((b,j)=>match(a.filter((_,i)=>i!==0&&i!==j+1)).map(r=>[[a[0],b],...r]));
}
const S=Array.from({length:64},(_,i)=>i).filter(i=>i%2===1&&pop(i)===3);
const M=match([0,1,2,3,4,5]);
const cols=M.map(m=>S.map(s=>+m.every(([a,b])=>((s>>a)^(s>>b))&1)));
const target=S.map(s=>s===7?4:0);
const seed=[2,4,6,7,11,13], coeff=[-1,-1,-1,2,1,1];
if(target.some((a,i)=>a!==seed.reduce((s,j,k)=>s+coeff[k]*cols[j][i],0)))throw Error("seed");
function spans(C){
 const B=target.map((x,i)=>[...C.map(a=>a[i]),x]);
 const val=x=>x===0?3:31-Math.clz32(x&-x), n=B.length,m=C.length;
 let r=0,j=0;
 for(;r<n&&j<m;r++,j++){
  let x=-1,y=-1,d=3;
  for(let i=r;i<n;i++)for(let k=j;k<m;k++)if(val(B[i][k])<d){x=i;y=k;d=val(B[i][k]);}
  if(x<0)break;
  [B[r],B[x]]=[B[x],B[r]];
  for(let i=0;i<n;i++)[B[i][j],B[i][y]]=[B[i][y],B[i][j]];
  const odd=B[r][j]>>d; // every odd unit is its own inverse mod 8
  for(let k=j;k<=m;k++)B[r][k]=B[r][k]*odd&7;
  if(B[r][m]&((1<<d)-1))return false;
  for(let i=r+1;i<n;i++){const t=B[i][j]>>d;
   for(let k=j;k<=m;k++)B[i][k]=B[i][k]-t*B[r][k]&7;}
 }
 return B.slice(r).every(row=>row[m]===0);
}
const totals=[0,0,0,0,0,0,0],good=totals.slice();
for(let b=1;b<1<<15;b++){const n=pop(b);if(n>6)continue;
 totals[n]++;if(spans(cols.filter((_,i)=>b>>i&1)))good[n]++;}
if(String(good)!=="0,0,0,0,0,0,6")throw Error("query census");
console.log({totals,good});
```

This separates two resources at a fixed optimal digit depth: repeated signed contributions versus physical query positions. The exponential upper bound concerns the latter and is not claimed optimal at general k.
