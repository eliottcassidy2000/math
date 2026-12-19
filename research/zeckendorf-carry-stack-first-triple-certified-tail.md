# The first triple carry stack, and a certified finite-depth tail

The [coexistence theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/437fe81bf576441ee1d9a5f63144941568ccb452/research/shannon-zeckendorf-carry-cut-double-exponential-depth.md) describes each occupied level h as the cylinder C_h given by R≡c_h mod 2^h, c_h=floor((2^h−1)α). The [supergeometric theorem](https://github.com/eliottcassidy2000/math/blob/46219a466593c6138af8f010e9afcbda1b655369/research/euler-zeckendorf-carry-stack-supergeometric-depth.md) bounds the late tail. The short-stack part can be evaluated with integer arithmetic without enumerating the address space.

Order the cylinders by level and connect C_h to the largest earlier cylinder containing it, when one exists. Cylinders that intersect are nested, so its depth d_h is exactly the number of marked levels forced by C_h, including itself. The event of at least m marks is the disjoint union of C_h with d_h=m, because those cylinders mark the first arrival of the m-th cut. The exact probability is therefore `Σ_(d_h=m) 2^(-h)`. Dropping all levels above K changes this probability by at most 2^(−K), the sum of their cylinder masses. This is the distribution of stack size, not of the deepest label.

For α=(sqrt(5)−1)/2, the first depth-three stack is (1,3,23). The exact computation below finds no fourth mark among levels through 2048, yielding the unconditional Haar upper bound 2^(−2048) for any four-mark stack. This is not an assertion that four marks are impossible. Through level 64, the depth-three cylinders have levels 23,24,26,31,42,43,44,47,48,49,50,53,62. Their combined mass is 3582010312708/2^64; the true mass of three or more marks is between that and 3582010312709/2^64.

~~~js
function isqrt(n) {
  let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}
}
const K=2048, c=[], mask=[], depth=[], parent=[], counts={};
let triple=0n;
for(let h=1;h<=K;h++){
  const u=mask[h]=(1n<<BigInt(h))-1n;
  c[h]=(isqrt(5n*u*u)-u)/2n;
  let j=h-1;
  while(j>0 && (c[h]&mask[j])!==c[j])j--;
  parent[h]=j;
  depth[h]=1+(depth[j]??0);
  counts[depth[h]]=(counts[depth[h]]??0)+1;
  if(h<=64 && depth[h]===3)triple+=1n<<BigInt(64-h);
}
if(counts[1]!==432||counts[2]!==1136||counts[3]!==480||
   Object.keys(counts).length!==3||parent[23]!==3||parent[3]!==1||
   triple!==3582010312708n)throw Error("stack census");
~~~

For scope, if the orbit {2^jα} is dense, every cylinder has descendants at arbitrarily high levels. Indeed, for fixed r and h≥r, the residue c_h mod 2^r equals floor(2^r {2^(h−r)α}−α) mod 2^r, and any chosen residue occupies a nonempty open arc. Under that hypothesis each finite stack extends, despite the tiny certified tail. No such density hypothesis is used in the census or tail bound, and neither the conditional construction nor the finite census gives a prime-wall estimate.
