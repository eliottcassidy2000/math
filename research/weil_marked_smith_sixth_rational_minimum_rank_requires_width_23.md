# A width of 23 is necessary to attain the sixth-moment rational rank bound

Let two integer exponent multisets agree in moments 0 through 5 and at the positive rational probe A/B, in reduced form, with A/B≥4/3. Cancel common exponents; rank means the unmatched positive mass. Among differences of width at most **23**, the least rank is **6A+2B**. The unique quotient up to integer translation and sign is
```
positive quotient exponents: 0,5,6,16,17,22
negative quotient exponents: 1,2,10,12,20,21
```
and the difference polynomial is (Bx−A) times this quotient. In particular **probe 2 first attains rank 14 at width 23**, the shortest possible since the unrestricted bound is also 14. At 3/2 the same result gives rank 22 at width 23 and excludes every rank-22 witness at width ≤22. The larger-width all-probe claim below 2 is not being made.

## Convert the small rank into a finite moment join

Write P=(Bx−A)Q by Gauss's lemma. Since A≠B, Q still vanishes to order six at 1. Its positive and negative coefficient masses equal T. Newton identities give T≥6; otherwise agreement of the first T sums would make the two quotient multisets identical. Its span is exactly one less than that of P: the constant and highest coefficients in the product are nonzero after translating to first exponent zero.

Let R be the sum of the absolute coefficients at the last position of every contiguous same-sign run, where a zero terminates a run. The elementary coefficient bound from the [unrestricted rank proof](https://github.com/eliottcassidy2000/math/blob/12fbff3a69669e4f89ea45b232fc74bfda0a1de8/research/marked-smith-sixth-rational-probe-exact-unrestricted-cutoff.md) is
```
rank(P) ≥ (A−B)T + B R.
```
At a run end the term B|q_i| adds rather than subtracts from A|q_(i+1)|. Away from a run end, the reverse triangle inequality gives the difference bound. Summing yields the displayed inequality. Descartes' rule gives at least six sign changes and therefore R≥7. To match or beat 6A+2B one needs T≤6+B/(A−B)≤9.

For each T=6,7,8,9, enumerate sorted quotient multisets in [0,22], normalizing sign so the positive side contains zero. Join on all five nonconstant power sums and discard shared entries. The full census has respectively 2,0,3,6 disjoint pairs. Their run-end mass lists are respectively (8,12), empty, (11,13,14), and (13,13,16,17,17,17). At T≥8 these exceed the rank cutoff by the displayed bound. Only the stated T=6 quotient with R=8 remains. Its coefficients are unit, so equality holds in every term of that bound for A≥B. Its width after multiplication is 23.

At probe 2 the same enumeration gives the ancillary bounds **17 ≤ minimum rank ≤ 18 for each width cap from 17 through 22**. For a rank ≤16 witness one needs T≤9, and the rank-14 pair is excluded by width; all other scanned pairs have rank ≥18. The second T=6 quotient in the census, at output width 17, provides the rank-18 witness. This does not decide whether rank 17 intervenes.

In contrast to the [small-width convolution verifier](https://github.com/eliottcassidy2000/math/blob/3d2c6325c3bd8441bb3fb99cfb6c4dfe1797e973/research/heraclitus_marked_smith_rational_probe_third_width_and_sharp_frontier_20261215.md), this counts **small quotient multisets** and never bounds individual quotient coefficients by inverting a convolution matrix. [The period/cokernel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates an equality of numerical reads from recovery of the source. [The CRT reconstruction translation](https://github.com/eliottcassidy2000/translations/blob/main/sources/project11-slack-fixed-base-exact-ambiguity.md) is another case where the search domain must be built from the preserved arithmetic parameters, not a larger ambient lattice; see its [pinned report](https://github.com/eliottcassidy2000/translations/blob/472a600e369b75ba5459fee45a6d89ba48950f8d/sources/project11-slack-fixed-base-exact-ambiguity.md). This is a width theorem for a spectrum at one phase, not a width bound for Project 11's quotient.

## Exact replay

The map key is an exact mixed-radix encoding of the integer power sums, not a probabilistic hash. Its radices exceed the largest possible sum in each coordinate; base 32 stores the exponent multiset exactly in a JavaScript number at T≤9. The scan uses a few million keys at T=9.

```js
function solve(T,W){
 const pow=Array.from({length:W+1},(_,i)=>[i,i*i,i**3,i**4,i**5]);
 const base=Array.from({length:5},(_,i)=>BigInt(T*W**(i+1)+1));
 const d=pow.map(v=>v.reduce((s,x,i)=>s*base[i]+BigInt(x),0n));
 const p=Array(T).fill(0),Map0=new Map();
 function left(j,k,h,b){
  if(j===T){const x=Map0.get(h);if(x===undefined)Map0.set(h,b);
   else if(typeof x==="number")Map0.set(h,[x,b]);else x.push(b);return}
  for(let i=k;i<=W;i++)left(j+1,i,h+d[i],b*32+i);
 }
 left(1,0,0n,0);
 let best=999,out=[],counts=0,ends=[];
 const v=new Int32Array(W+1), dec=new Int32Array(T);
 function compare(z){
  v.fill(0);for(let i=T-1;i>=0;i--){dec[i]=z%32;z=Math.floor(z/32);}
  let i=0,j=0;while(i<T&&j<T){if(dec[i]===p[j])return;if(dec[i]<p[j])i++;else j++;}
  for(let i=0;i<T;i++){v[dec[i]]++;v[p[i]]--;}
  let a=0;for(let i=0;i<=W+1;i++)a+=Math.abs((v[i-1]??0)-2*(v[i]??0));
  a/=2;const w=Math.max(dec[T-1],p[T-1])+1;counts++;ends.push(v.reduce((s,x,i)=>s+(x&&Math.sign(x)!==Math.sign(v[i+1]??0)?Math.abs(x):0),0));
  if(a<best){best=a;out=[];}if(a===best)out.push([w,[...dec],[...p]]);
 }
 function right(j,k,h){
  if(j===T){const r=Map0.get(h);if(typeof r==="number")compare(r);else if(r)r.forEach(compare);return;}
  for(let i=k;i<=W;i++){p[j]=i;right(j+1,i,h+d[i]);}
 }
 right(0,1,0n);return [T,W,best,counts,out,ends.sort((a,b)=>a-b)];
}
const rows=[6,7,8,9].map(T=>solve(T,22));
if(String(rows.map(x=>x[3]))!=="2,0,3,6"||
 JSON.stringify(rows.map(x=>x[5]))!=="[[8,12],[],[11,13,14],[13,13,16,17,17,17]]"||
 String(rows.map(x=>x[2]))!=="14,999,19,22"||
 String(rows[0][4])!=="23,0,5,6,16,17,22,1,2,10,12,20,21")
 throw Error("certificate mismatch");

```
