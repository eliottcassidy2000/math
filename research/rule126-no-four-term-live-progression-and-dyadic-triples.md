# Rule 126: no four equally spaced live hits in one column of a reset block

In the public single-cell orbit, fix a dyadic time block \(L\le t<2L\), \(L=2^m\), a spatial column, and any positive integer step \(h\). No four times in that block in arithmetic progression are all live in the chosen column. Three are possible. The dyadic triple counts in the square panel \(0\le x<L\), counting every triple at every column, are
\[
 C_m(1)=(3^{m-1}-1)/2,\qquad
 C_m(2^k)=3^{k-1}(3^{m-k-1}-1)\quad (1\le k<m).
\]
The exclusion is valid for the full cone; the formulas are for the stated square panel. This refines the [two-time overlap law](https://github.com/eliottcassidy2000/math/blob/79f84529acdebfafe0b6e638fc47f8ceb882d3a4/research/fermat-rule126-stationary-dyadic-time-overlap.md).

## The first varying bit

Write \(d=2L-1-t\), and reflect the column if needed. A live address obeys \(x=d+2j+\epsilon\) with \(d\mathbin{\&}j=0\) and \(\epsilon\in\{0,1\}\). The [Gray incidence law](https://github.com/eliottcassidy2000/abstract-structures/blob/603a717653fda3b7094240b412af54d52f682d7d/abstract-concepts/rule126-joint-live-columns-gray-incidence.md) is an equivalence on the square panel: if \(d_i=1\) then \(x_i\oplus x_{i+1}=1\oplus d_{i+1}\), where subscripts are binary digits. Its necessity on the full cone follows directly by adding \(d+2j+\epsilon\). If \(c_i\) is the carry into bit \(i\), then \(j_{i-1}=1\) forces \(c_i=0\): indeed \(d_{i-1}=0\), and inductively the two other terms \(j_{i-2},c_{i-1}\) cannot both be one. At \(d_i=1\), one has \(j_i=0\), and \(c_{i+1}=j_{i-1}\oplus c_i\). The two displayed Gray digits then follow by XOR.

Take \(k=v_2(h)\). In four offsets \(d,d+h,d+2h,d+3h\), the \(k\)-th bits alternate. The two offsets with \(k\)-th bit 1 differ by \(2h\), so their bits at \(k+1\) are opposite. They request different values of the *same* Gray bit in the fixed column. This is impossible. It proves more than just forbidding all four: in any such progression the same index class modulo four is forbidden throughout the block. Three are attained already at \(x=2,d=0,1,2\) for \(L\ge4\).

## Enumerating triples with dyadic step

For \(h=1\), the triple must start at an even offset, since otherwise its first and third entries conflict at bit zero. Its offsets are \(2e,2e+1,2e+2\); the high parts are \(e,e,e+1\), which give exactly the lag-one constraints of a panel one bit smaller. At the low bit only the middle offset contributes a constraint; it pins one extra Gray bit. Thus \(C_m(1)=N_{m-1}(1)\), giving the first expression (including the empty panel of triples at \(m=1\)).

For \(h=2^k\), \(k\ge1\), bit \(k-1\) must vanish in the common low part. Otherwise its guard sees the alternating bit \(k\) and asks for opposite values. Above the low \(k\) digits is a unit-step triple. At each of the bottom \(k-1\) positions the common offset digit can be zero with two Gray choices, or one with a single forced choice. At position \(k-1\) there are two free Gray choices. This gives \(C_m(2^k)=2\cdot3^{k-1}C_{m-k}(1)\). Here the Gray variables are independent because the top spatial bit in the panel is fixed to zero.

## Uniform bound in any arithmetic sampling window

In any \(2^s\) successive terms with step \(h\), the bits of the offsets at positions \(k,\ldots,k+s-1\) run once through all \(s\)-bit words, because after removal of the common low \(k\) bits the increment is odd. Keep only the \(s-1\) Gray tests internal to these digits. Among words that satisfy the tests so far, let \((A,B)\) be counts ending with 0 or 1. Adding one digit transforms this pair to either \((A+B,A)\) or \((A,A+B)\). Starting from \((1,1)\), the sorted pair is bounded by \((F_s,F_{s+1})\) after \(s\) digits, by induction. Therefore at most \(F_{s+2}\) terms are live, uniformly in the column, step and phase. This bound is attained over the whole \(h=1\) panel by the alternating binary column whose highest bit is 1: its internal Gray bits all equal 1, and with top outside bits zero the allowed offsets are exactly the words with no adjacent ones. In particular \(O(n^{\log_2\varphi})\) bounds the number of live terms among \(n\) arithmetic samples in any one reset block, uniformly in the step; one can extend the abstract low-bit list to the next power of two, even if the padded samples are not in the reset block.

This is a zero-density and dependence statement for Rule 126. It does not give a bound for the Rule 30 single-seed center or the integer Gilbreath conjecture, which have no such reset Gray identity.

## Direct replay

The code compares 349,524 actual cell values against the digit predicate, checks 25,390,860 four-term windows, and checks all 45 dyadic triple counts through panels of width 512.

```js
let cells=0,windows=0, triples=0;
const K=512,B=1n<<1050n,cap=(B<<1051n)-1n;
const F=z=>(((z<<1n)|z|(z>>1n))^((z<<1n)&z&(z>>1n)))&cap;
const zs=[B];for(let t=1;t<2*K;t++)zs.push(F(zs[t-1]));
const pow3=i=>3**i;
for(let m=1;m<=9;m++){
 const n=1<<m, T=2*n-1;
 const rows=Array.from({length:n},(_,x)=>Array.from({length:n},(_,d)=>{
   const z=Boolean(zs[T-d]&(B<<BigInt(x)));
   if(z!==(x>=d&&!(d&((x-d)>>1))))throw Error([m,x,d]);
   cells++;return z;
 }));
 for(let h=1;3*h<n;h++)for(const row of rows)for(let d=0;d+3*h<n;d++){
  windows++;if(row[d]&&row[d+h]&&row[d+2*h]&&row[d+3*h])throw Error([m,h,d]);
 }
 for(let k=0;k<m;k++){
  const h=1<<k;let a=0;
  for(const row of rows)for(let d=0;d+2*h<n;d++)a+=row[d]&&row[d+h]&&row[d+2*h];
  const expected=k===0?(pow3(m-1)-1)/2:pow3(k-1)*(pow3(m-k-1)-1);
  if(a!==expected)throw Error([m,k,a,expected]);
  triples++;
 }
}
console.log(cells,windows,triples);
```
