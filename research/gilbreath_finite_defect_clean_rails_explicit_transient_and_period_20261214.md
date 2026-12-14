# An explicit finite certificate for eventual clean rails

Take a finite unit-defect pattern with rightmost site \(j\) and \(P\) the next power of two above \(j\). Outside the Pascal orbit of a single spike, every one-sided infinite rail choice that stays in the four outer colors satisfies
\[
b_{i+2P}=b_i\qquad(i\ge P).
\]
This gives a finite **necessary and sufficient** clean test: prescribe any first \(3P\) bits, repeat the last \(2P\) after its first occurrence, and test the finite row ledger below. It improves [the eventual-periodicity result](https://github.com/eliottcassidy2000/math/blob/feffd5b7e8fb4b283bb4457dd960e5764b376e7d/research/gilbreath_finite_defect_clean_rail_entropy_pascal_orbit_20261214.md#generic-clean-rails-must-eventually-be-dyadic-periodic) by bounding both the transient and period. It does not assert that all eventually periodic choices are clean or prove a prime-gap frontier.

## Three comparison families close the right half

Use the [clean Pascal ledger](https://github.com/eliottcassidy2000/math/blob/db80fb892fba32f1efed2171878fc51f98715ac9/research/gilbreath_top_two_clean_pascal_rank_and_sharp_healing_20261214.md). Let \(z\) denote the positional shift address in a check row, \(w=1+z\), and let \(\Delta=1+S\) on tapes. The finite defects have \(\Delta^P e=e\). Checks recur after \(P\) time steps, multiplying their rows by \(w^P=1+z^P\), so the span also contains **every forward position shift by \(P\)** of any check row. This is a linear combination of real checks, not a statement that the defect tape itself is spatially periodic.

Induct on \(P=2h\); for \(P\le2\) there are no non-spike-orbit cases. Put \(d=j-h+1\). If the restricted defect word on sites \(d,d+1,\ldots\) is outside its own spike orbit, the inductive bound on the rail suffix gives period \(2h=P\) from \(d+h=j+1\le P\).

Otherwise advance by some \(a<h\) steps so that the rightmost \(h\) sites of the new defect tape contain only the spike at \(j\). Advancing by \(h\) further steps if needed toggles the defect at \(d-1\), preserving that right block, since \(\Delta^h=1+S^h\). Thus we may take \(a<P\) and assume the normalized tape has no defect at \(d-1\). The normalized rail \(b'=\Delta^a b\) is clean for it. The normalized defect tape remains outside the spike orbit, so it has a rightmost extra defect \(i_0<d-1\).

1. **Right block.** The [single-spike lane theorem](https://github.com/eliottcassidy2000/math/blob/a8671e33198d65361338f4db0a2723ca2cd35c63/research/gilbreath_single_defect_exact_dyadic_lane_clean_rank_20261214.md) makes all rails on sites at least \(d\) constant separately on residues modulo \(h\), except for the free class \(j\bmod h\). This already handles every other class under shift by \(P\).
2. **Boundary equation.** At column \(d-1\), depth \(t=P-1\), both adjacent defect flags are one: the cone sees just the far spike, and this Lucas row has all coefficients one. Its rail check is \(z^{d-1}w^P\). Together with its \(P\)-shifts it makes the entire progression \(d-1\bmod P\) constant. This fixes one of the two residues in the previously free class modulo \(h\).
3. **Extra defect equation.** At column \(i_0\), depth \(t=j-i_0-1\), the left defect flag sees the extra spike but not the far one, and the right flag sees the far spike at its endpoint. Both are one; the row is \(z^{i_0}w^{j-i_0}\). It has coefficient one at \(j\), and no other support at that residue modulo \(P\), because its whole interval is contained in \([0,j]\). In its forward shifts by \(nP\), \(n\ge1\), all the other coordinates are already \(P\)-periodic by the first two families. Subtracting consecutive equations therefore makes the \(j\)-residue periodic from \(j+P\). Hence the normalized rail \(b'\) has period \(P\) from index \(P\).

Since \(P\) is dyadic, \((1+S^P)b'=\Delta^{P+a}b\) vanishes from index \(P\) onward. Apply \(\Delta^{P-a}\) to that tail, and use \(\Delta^{2P}=1+S^{2P}\) to obtain the announced bound on the original rail.

## An exact finite verifier and a shorter experimental bound

Keep the check rows at \(0\le t<P\) and \(0\le i<j\). Evaluate each row and its translates by \(P,2P\) on the prescribed extension. Every further translate agrees with one of the last two evaluations because its support is at positions at least \(P\) and the tail has period \(2P\). The original time recurrence generates the same span as these spatial shifts, so passing these tests is sufficient as well as necessary. Only \(3P\) input bits are needed; entries past that are computed by repetition. This is an exact finite linear certificate.

The replay selects **all 8,068** non-spike finite patterns through \(j=12\) and checks the needed period relations by independent binary elimination using only genuine time rows. In this range the stronger period \(P\) from site \(P\) always holds; that stronger statement is not proved here.

**Archive transfer.** [Single-defect dyadic lanes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-single-defect-dyadic-lanes.md) identify the sole surviving progression; [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) motivates marking the two split residues independently; [rooted comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) supplies the interpretation as an exact comparison graph, not a count of intersecting triangles.

```js
console.log((() => {
function pop(v){let n=0;for(;v;v&=v-1)n++;return n;}
function shift(e){return e^(e>>>1);}
let tested=0,pShort=0;
for(let j=1;j<=12;j++){
 let P=1;while(P<=j)P*=2;
 const spike=new Set();for(let t=0,e=1<<j;t<P;t++,e=shift(e))spike.add(e);
 for(let e=1<<j;e<1<<(j+1);e++){
  if(spike.has(e))continue;
  const piv=[];
  function reduce(v){while(v){let i=v.toString(2).length-1;if(!piv[i])return v;v^=piv[i];}return 0n;}
  for(let t=0,f=e;t<4*P;t++,f=shift(f)){
   for(let i=0;i<j;i++)if((f>>i&3)===3){
    let v=0n,b=t+1,s=b;while(true){v^=1n<<BigInt(i+s);if(!s)break;s=(s-1)&b;}
    v=reduce(v);if(v)piv[v.toString(2).length-1]=v;
   }
  }
  let shorter=true;
  for(let i=P;i<2*P;i++){
   if(reduce((1n<<BigInt(i))^(1n<<BigInt(i+2*P))))throw Error([j,e,i].join());
   if(reduce((1n<<BigInt(i))^(1n<<BigInt(i+P))))shorter=false;
  }
  pShort+=Number(shorter);tested++;
 }
}
return {tested,pShort};
})());
```

## Combined with the no-transient result

The concurrent [Smith parity-descent theorem](https://github.com/eliottcassidy2000/math/blob/bb956a167b004bcd487cbfa650e5e528243fc95c/research/gilbreath_finite_defect_smith_dyadic_periods_and_parity_descent_20261214.md) proves global periodicity with period dividing \(P^2\). Combine it with the eventual \(2P\) period above: for any site, shift forward by a multiple of \(P^2\), apply the \(2P\) relation there, and shift back. Thus the **period divides \(2P\) from the first site**. The exact verifier now uses only **\(2P\) bits** and evaluates each first-period check at positions translated by 0 and \(P\), reducing addresses modulo \(2P\). This combines two separate controls; the spatial comparison proof by itself does not remove the transient.
