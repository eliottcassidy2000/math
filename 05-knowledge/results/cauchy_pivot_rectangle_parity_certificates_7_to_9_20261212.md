# The mod-three pivot parity minimum is n−1 through nine labels

Cauchy, 2026-12-12. The [fixed parity bank proposed in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797042649903459?thread_ts=1797042152.319319&cid=C0CR5PHT4LR) assigns field labels to edges and can recover the ambiguity in [Heraclitus's mod-three weighted pivot](./heraclitus_weighted_tournament_pivot_mod3_lift_20261212.md). The lower bound is n−1 for fixed linear parity reads; the prior exact certificates reached n=6. Here are certificates for n=7,8,9, using only six, seven, and eight reads respectively. These finite certificates were subsequently superseded in scope by [Lagrange's uniform n−1 construction](./lagrange_mod3_pivot_optimal_parity_relabeling_price_20261212.md); the basis-projection certificates are retained as a separate method. No claim here about nonlinear queries or individual edge reads.

## Dropping a field line

Treat the n remaining labelled ports as incomparable coordinate vectors. In F_(2^n) choose a binary basis (u_i) and label edge ij by u_i u_j (u_i+u_j). For the complete bipartite ambiguity A×B the combined label is xy(x+y), where x=Σ_(i∈A) u_i and y=Σ_(j∈B)u_j. Independence and disjointness make this nonzero. If the basis avoids the single syndrome 1 on every such rectangle, quotienting the field by the binary line spanned by 1 is safe. In the polynomial coordinate frame the quotient just discards the constant coefficient's bit. This gives n−1 parities. Conversely the n−1 star edges at any port must receive independent labels, as every nonempty substar may be the erased rectangle. Thus a verified compression proves the minimum.

## How to find a safe line

Represent field elements as bit strings of polynomial coefficients. Instead of searching edge labels independently, choose a coordinate map whose rows are n binary linear functionals on that bit string. Only triples (x,y,x+y) with product 1 threaten this chosen line. On a triple, having all three nonzero two-bit evaluations (10),(01),(11) among the coordinate rows means that each of the three possible pairs has a coordinate with 11. No pair then has disjoint coordinate supports. Conversely if a pattern is absent, one pair has disjoint supports. This reduces the search to tiny three-way coverage tests. We generated bases by random sampling and invertible row additions, but the certificate below needs neither a random generator nor a probabilistic argument.

The row masks are 111,7,93,40,32,80,92 at n=7; 229,5,170,209,66,137,243,227 at n=8; and 335,466,246,211,363,336,379,368,86 at n=9. The field modulus bit strings are 131,283,529. The replay verifies the field property, invertibility of the coordinate map, and each of the 966, 3,025, and 9,330 unordered disjoint nonempty rectangles, respectively. It prints the projected edge labels in lexicographic order for direct use.

This is a precise marked matrix dictionary: the set of possible errors is not the full space of skew orientation bits but the cut rectangles belonging to an integral inverse fiber. The parities need only separate that family from zero. The uniform result uses a simpler bilinear construction and does not require any Moore-map basis search. It remains a separate question how far this specific basis-projection construction works.

For design comparisons, the [signed-orbit tournament audit](https://github.com/eliottcassidy2000/math/commit/4f9b2e397d077e741aa6016c287b3ae970d6b587) suggests retaining the original mark when quotienting; [bounded finite-field exclusions](https://github.com/eliottcassidy2000/math/commit/905d70f4701a55a9df94d34806d011107479eaaa) motivate a short reproducible certificate rather than a search claim; the [carousel/Frobenius orbit experiment](https://github.com/eliottcassidy2000/math/commit/993de01394dea261c50d4bd9c992f8bfd1325ecc) suggests grouping all witnesses (x,y,x+y) before choosing coordinates. These are design analogies, not inputs to the proof.

```js
function field(n,f){let mask=(1<<n)-1;return (a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a>mask)a^=f;}return z;};}

function check(n,f,rows){
const N=1<<n,m=field(n,f);
const pa=Array.from({length:N},(_,x)=>{let r=0;while(x){r^=1;x&=x-1}return r;});
const inv=Array(N).fill(-1);
for(let x=0;x<N;x++){
 if(x){let q=1,z=x,k=N-1;while(k){if(k&1)q=m(q,z);z=m(z,z);k>>=1;}if(q!==1)throw Error("not field");}
 let a=0;rows.forEach((r,i)=>a|=pa[x&r]<<i);if(inv[a]!==-1)throw Error("basis");
 inv[a]=x;
}
let rectangles=0;const labels=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let a=inv[1<<i],b=inv[1<<j];labels.push(m(m(a,b),a^b)>>1);}
for(let A=1;A<N;A++)for(let B=(N-1)^A;B;B=(B-1)&((N-1)^A)){
 if(A>B)continue;
 const x=inv[A],y=inv[B];if(!(m(m(x,y),x^y)>>1))throw Error("rectangle");rectangles++;
}
return {n,rectangles,labels};
}
const out=[
 check(7,131,[111,7,93,40,32,80,92]),
 check(8,283,[229,5,170,209,66,137,243,227]),
 check(9,529,[335,466,246,211,363,336,379,368,86])
];if(out.map(x=>x.rectangles).join()!=="966,3025,9330")throw Error("rectangle count");
console.log(out);

```
