# An exact partial-period decoder for the signed Collatz race

The [uniform transfer to actual seeds](https://github.com/eliottcassidy2000/math/blob/3b2a6ee966c1c509c9562a20960c5fa3940a9ddb/research/collatz-coefficient-race-uniform-through-logarithmic-depth.md) works up to an incomplete binary period provided the incomplete part is counted exactly, rather than replaced by its length times the full-period density. Here is a carry decoder for any interval and an exact cancellation formula at the half-period.

For a valid coefficient prefix of length l, retain its seed residue r in [0,2^l), its odd count q, terminal odd run c, and the integer x=T_s^l(r), computed as an affine chart even if r=0 or otherwise outside the positive seed domain. Then for seed r+2^l H the current value is x+3^q H. To append the next seed bit b, evaluate y=x+3^q b. Its parity is the newly appended orbit parity. Apply the chosen shortcut to y, and retain the same residue convention. Keep the child precisely if the new run is less than three and 3^(new q)≥2^(l+1). Each state corresponds to exactly one low-bit address; each address is visited once. This is an exact integer algorithm with O(Σ_(l≤m) C_l) nodes, rather than enumerating 2^m starts. At each node, an arbitrary interval can be pruned when it cannot meet the low-bit residue class. The integer carry is needed to name the children: knowing q and the run alone gives how many, not which physical bit.

## Half a period

At depth m−1, consider the two length-m extensions of a surviving parent. Let a₀,a₁ be the indicators that appending an even or odd *orbit* bit respectively stays alive. Let x be the carry computed on the parent's least seed residue. The little-endian seed bit b=0 goes in the lower half-period; its orbit bit is x mod 2. Thus the lower-half count minus upper-half count is the exact sum
```
                  Σ_(surviving parents) (-1)^x (a₀−a₁).
```
Every two-child parent cancels exactly. Every one-child parent contributes a signed unit, with sign from the marked carry and from which parity is allowed. This isolates the discrepancy problem to estimating that signed sum; unweighted prefix counts do not determine it. On the minus rail, negating seeds interchanges the two maps and preserves parity, so the half-period counts exchange. The possible boundary residue 2^(m−1) and the zero residue are both even and cannot survive at step one.

For the actual signed race and an interval of positive seeds, the [polynomial exceptional-height bound](https://github.com/eliottcassidy2000/math/blob/3b2a6ee966c1c509c9562a20960c5fa3940a9ddb/research/collatz-coefficient-race-uniform-through-logarithmic-depth.md) bounds the number of disagreement seeds in [1,X] by O(m^A), independently of residue truncation. If an interval is entirely above that height, the decoder itself gives the exact actual-race count.

## Replay

```js
function half(m,s=1n){
 const P=[1n];for(let i=1;i<=m;i++)P.push(3n*P.at(-1));
 let total=0,low=0,twins=0,singles=0,delta=0;
 function go(i,r,x,q,run){
  if(i===m){total++;low+=Number(r<(1n<<BigInt(m-1)));return;}
  const allowed=k=>(k===0||run<2)&&P[q+k]>=(1n<<BigInt(i+1));
  if(i===m-1){
   const a=+allowed(0),b=+allowed(1);
   twins+=a*b;singles+=a^b;delta+=(x&1n?-1:1)*(a-b);
  }
  for(const b of [0n,1n]){
   const y=x+b*P[q],k=Number(y&1n);
   if(allowed(k))go(i+1,r+(b<<BigInt(i)),(k?3n*y+s:y)/2n,q+k,k?run+1:0);
  }
 }
 go(0,0n,0n,0,0);
 if(2*low-total!==delta||total!==2*twins+singles)throw Error("carry");
 return [total,low,total-low,twins,singles];
}
const want=[[16,3,1,2,0,3],[20,9,4,5,1,7],[24,15,7,8,0,15],[32,68,29,39,1,66],[40,409,199,210,11,387],[48,1655,834,821,98,1459]];
for(const [m,...w] of want){
 if(half(m).join()!==w.join())throw Error(m);
 if(half(m,-1n).join()!==[w[0],w[2],w[1],w[3],w[4]].join())throw Error("reflection");
}
```
This is an exact finite count and a signed-discrepancy reduction, not an asymptotic claim for a fixed fraction of a binary period, nor a continuation past 111.
