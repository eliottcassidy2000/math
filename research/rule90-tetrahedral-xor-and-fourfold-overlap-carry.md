# A four-vertex XOR microcosm for overlapping Rule 90 triangles

## Six relational reads, one crossed discrepancy

For four named bits x_0,x_1,x_2,x_3 write c_ij=x_i XOR x_j on the six edges of K4. Use a fixed reference tournament if these bits are read as arc reversals: these are then the cut-switching orbit of that reference, not all 64 labeled tournaments. The edge record has three degrees of freedom, and an overall XOR of 1 on the four sites is not seen. Its complementary invariant on a general six-bit board is the triangle circulation: the four triangle XORs sum to zero and have rank three (set the root star to zero by switching, leaving the three chords). Do not identify the eight cut patterns with an unmarked tiling census just because their counts agree.

Each of the three pairings of opposite edges has the same discrepancy:
```
c_01 XOR c_23 = c_02 XOR c_13 = c_03 XOR c_12
                 = x_0 XOR x_1 XOR x_2 XOR x_3.
```
Take one edge of each opposite pair. The eight possible banks are four rooted stars (rank three, recover the whole cut record), and four triangles (rank two, miss the fourth vertex and the crossed discrepancy). The cheapest fixed way to read only the crossed discrepancy is two opposite edges. These are literal shape rules, not just equality of two counts. A single marked vertex is necessary and sufficient if the observation also has to distinguish the all-zero and all-one boards, or recover their exact overlap load rather than its value up to complementation.

## Rule 90 identifies the mixed derivative, not the integer overlap

In sheared coordinates Rule 90 evolves by multiplication by 1+z. A single-source time-t row is the Sierpiński footprint with polynomial (1+z)^t: it occupies the submasks of t. At four physical shifts 0,a,b,a+b, with a=2^i and b=2^j, i<j, the crossed discrepancy is exactly
```
(1+z)^t(1+z^a)(1+z^b) = (1+z)^(t+a+b).
```
Its number of odd cells is 2^popcount(t+a+b). Hence binary carries can reduce that count instead of creating four independent copies.

Here is a separate exact count for **all four** packets to be present in an output site. If t has a zero at bit i or bit j, the count is zero. Otherwise let r_i and r_j be the numbers of consecutive ones starting at bits i and j in t, and w=popcount(t). Then
```
same run (j<i+r_i):    2^(w-r_i) [ 2^r_i − 2^(j−i) − 1 ],
different runs:       2^(w-r_i-r_j) (2^r_i−1)(2^r_j−1).
```
To prove this, translate to the smallest of the four submask addresses, y, and test y,y+a,y+b,y+a+b. Adding a single dyadic unit can carry inside the run that starts at that bit but must not spill across the following zero. In different runs the two tests are independent; each run has exactly one excluded address. In the same run the largest addition, 1+2^(j−i) in local units, is the strongest test: the local address has to be strictly below 2^r_i minus that addition. All lower additions then fit. Uninvolved submask bits are arbitrary. This explains which cancellations the tetrahedral comparisons hide. For instance (t,a,b)=(11,1,2) gives two all-four sites, whereas (5,1,8) gives none; both crossed discrepancy words are the exact same Rule 90 row (1+z)^14.

## Wraparound: exact missing bit count, not just a reflection symmetry

On an N-site circular tape, let v=v₂(N) and m=min(t+a+b,2^v). The crossed-discrepancy read loses exactly m bits. Indeed the map is multiplication by (1+z)^(t+a+b) modulo z^N−1; the multiplicity of the root 1 there is 2^v, and multiplication by a polynomial has kernel dimension equal to the degree of its gcd with the modulus. Exactly m consecutive original-site bits restore the tape. The difference between two candidates is in the same kernel as the order-m difference; that recurrence has unit constant and leading coefficients, so an m-site zero run forces the difference to vanish around the cycle. No smaller binary anchor bank can suffice. At odd N just one anchor is needed, and at a dyadic N eventually the whole discrepancy word vanishes. The marked lift is a real dimension count, not a convention.

Three archive draws: [the Golay pair-shell dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clebsch-gewirtz-pair-shell-golay-flag-bridge.md), [Gilbreath deadline staircases](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-positive-origin-deadline-staircase.md), [marked bridge and Bott threshold registers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-marked-bridge-bottleneck-and-periodic-threshold.md). The pair shells suggested keeping both opposite-edge perspectives; the staircase suggested charging the actual overlapping cell; the marked bridge suggested keeping an explicit anchor across the circular seam. These are exact statements for the parity model and overlapping Sierpiński packets, not upper bounds on the integer Gilbreath collar.

```js
const pop=n=>n.toString(2).replace(/0/g,'').length;
const run=(t,i)=>{let r=0;while(t&(1<<(i+r)))r++;return r;};
function pred(t,i,j) {
 if(!(t&(1<<i))||!(t&(1<<j)))return 0;
 const u=run(t,i),v=run(t,j),w=pop(t);
 return j<i+u ? ((1<<u)-(1<<(j-i))-1)*2**(w-u)
      : ((1<<u)-1)*((1<<v)-1)*2**(w-u-v);
}
for(let t=0;t<256;t++)for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
 const a=1<<i,b=1<<j;let n=0,z=0;
 for(let y=-a-b;y<=t;y++){const E=[0,a,b,a+b].map(c=>+(y+c>=0&&((y+c)&~t)===0));if(E.every(Boolean))n++;z+=E.reduce((a,b)=>a^b,0);}
 if(n!==pred(t,i,j)||z!==2**pop(t+a+b))throw Error([t,i,j,n,z]);
}
```
