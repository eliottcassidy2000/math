# Triangular locator thresholds for any number of whole-cell faults

Extend the [hidden-scale merger family](https://github.com/eliottcassidy2000/math/blob/8a84f86fba0cdec22cdedfa5b81c7cb62f00b99b/research/collatz-unknown-merger-scale-adaptive-bit-lower-bound.md) and the [two-fault aperture result](https://github.com/eliottcassidy2000/math/blob/214061e5a7244994fbc8a9a883278e7cfdfd618c/research/collatz-two-bad-cells-fast-locator-apertures.md). The input is one promised table from G signed merger pairs; decide zero versus two broken gaps by querying bits, when at most f distinct physical cells report arbitrarily. The transpose of a cell is not an extra physical copy.

At radius R+r let T_r=r(r+1)/2. Plus has T_r cross-band locator cells; minus has T_r−1 for r≥1 (both have zero if r=0). For every fixed r,f the exact order in G is:

* Impossible if (r+1)²<2f+1.
* Θ(G) if (r+1)²≥2f+1 but the locator count is at most f.
* Θ(log(G+1)) if the locator count is at least f+1. At the critical count of exactly f+1 locators, the sharp leading cost is **(f+1)log₂G+O_f(1)**.

Thus the first logarithmic radius has T_r≥f+1 on plus and T_r≥f+2 on minus. The two disagree exactly at f=T_r−1, when minus takes one additional shell.

## The actual edge-index dictionary

The wrapped physical cells are (R+t,R+j), 0≤j≤r and −j≤t≤j. Plus locators are the t>0 cells. Minus locators are the t<0 cells other than (j,t)=(1,−1). Send a locator to the unordered edge {|t|,j+1}. This identifies the plus locator indices with E(K_(r+1)) and the minus ones with the same set missing {1,2}. The inclusion from shell to shell is ordinary vertex addition. The first three nontrivial counts are 3, 6, 10, giving the edge sets of a triangle, a tetrahedron and K5. At the last step take disjointness of labels as adjacency: KG(5,2) is Petersen, and the minus deletion is a Petersen vertex deletion. Therefore for nine bad cells plus first achieves logarithmic work at R+4 and minus at R+5. This is an exact dictionary of indices and their derived disjointness, not adjacency in the multiplication table, a metric Pythagorean assertion or Collatz descent.

## Arithmetic and error correction

Start the even lift exponents k at an even k₀ with 2^k₀>r²+2; subsequent exponents differ by 12. Set J=max(k)+11 and R=3·2^J. Use the cited three-choice CRT adjustment for the eleven-bit deficit block. The wrapped residue is d+(j+t)R+jt, where d is either class deficit. The shift jt cannot cross two lower 2^k boundaries. Plus has low k bits all ones, so a carry occurs exactly when jt>0. Minus has low k bits equal to one, so borrowing occurs exactly when jt≤−2. The magnitude bound on jt and the location of the active eleven-bit block forbid a carry or borrow through that entire block. Nonlocators differ from their own fixed background only inside the true band. For a locator the guard at bit h+11, in a nonfinal band h, reads [k≤h] on plus and [k>h] on minus. Cells outside the wrapped triangle never wrap for this family: if j<0 or t<−j their product is below the order; on the boundary t=−j the deficit exceeds j². All wrapped cells have quotient one.

At a nominated band read its low nine bits in each of 2f+1 wrapped cells. Each honest cell reports 0 or 511 if inactive. The active pairs are 203/215 on plus and 296/308 on minus, with known +1 or −1 shifts in locator cells. Majority classifies the nomination as inactive or one of the classes. With f+1 locators, search them separately and verify the at most f+1 nominations; an honest locator nominates the true band. Reuse the search cells in the verification majority if necessary, caching any bit already read. The cost is at most (f+1)ceil(log₂G)+9(f+1)(2f+1). With insufficient locators, corrupt them all and answer background elsewhere. Leaving any band untouched leaves both classes possible, forcing at least G probes. Checking every band gives a linear upper bound. With fewer than 2f+1 wrapped cells, partition the distinguishing cells of a same-band opposite-class pair between two sets of at most f faults; both states can then give the same entire transcript. Finally even a fault-free decision tree needs a class-distinguishing node for each band, since any one bit separates at most one band, giving the logarithmic lower bound.

### Leading coefficient at the threshold

There are L=f+1 locators. For each locator j keep a candidate set I_j of bands supporting both classes when only j is an honest locator; all nonlocator cells must stay honest in this restricted adversary. A query to j eliminates at most one band from I_j where its two class replies differ, then keeps the larger half of the rest. Other locator candidate sets are unaffected by this reply, since they allow j to be bad. A query to a nonlocator can be answered with its fixed background, deleting at most one band from each I_j. If j receives q_j queries and the nonlocators receive q₀ in total, the recurrence gives |I_j|≥G·2^(−q_j)−q₀−1. A correct leaf must empty every I_j. Therefore
```
q ≥ L log₂G + q₀ − L log₂(q₀+1).
```
For fixed L the last two terms are bounded below by a constant. Combined with the preceding upper bound, this proves the leading coefficient. The argument does not price the leading coefficient when more than f+1 locators are available.

## Exact replay

The arithmetic below independently checks 6,098,176 band reads, on both rails with r from 0 through 40, eight possible true bands and both classes. The proof, not that finite range, gives the general threshold.

```js
let checked=0;
for(const s of [1n,-1n])for(let r=0;r<=40;r++){
 let k0=2;while((1n<<BigInt(k0))<=BigInt(r*r+2))k0+=2;
 const K=Array.from({length:8},(_,i)=>BigInt(k0+12*i)),J=K.at(-1)+11n,R=3n<<J;
 const base=s>0n?(1n<<J)-1n:1n,C=s>0n?296n:1228n;
 for(const k of K){
  const B=1n<<k;let d;
  for(let l=0;l<3;l++){
   const x=(base&~(2047n<<k))|(((s>0n?215n:308n)+512n*BigInt(l))<<k);
   if((x+s+B*C)%3n===0n)d=x;
  }
  if(!d)throw Error("deficit");
  for(let f=0;f<2;f++){
   const dd=d-12n*BigInt(f)*B,m=R*R-dd;
   for(let j=0;j<=r;j++)for(let t=-j;t<=j;t++){
    const u=BigInt(j*t),P=(R+BigInt(t))*(R+BigInt(j)),loc=s>0n?u>0n:u< -1n;
    const v=P%m;if(P/m!==1n||v!==dd+BigInt(j+t)*R+u)throw Error("wrap");
    for(const h of K){
     const x=(v>>h)&511n,w=h===k?(s>0n?215n:308n)-12n*BigInt(f)+(loc?s:0n):
       s>0n?(loc&&h<k?0n:511n):(loc&&h<k?511n:0n);
     if(x!==w)throw Error("band");
     if(loc&&h!==K.at(-1)&&((v>>(h+11n))&1n)!==BigInt(s>0n?k<=h:k>h))throw Error("guard");
     checked++;
    }
   }
  }
 }
}
if(checked!==6098176)throw Error("count");
```
