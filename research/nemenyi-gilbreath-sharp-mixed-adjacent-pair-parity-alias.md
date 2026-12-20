# Sharp mixed-adjacent-pair alias threshold in Gilbreath's parity row

[Mixed-parity pair-sum certificates](https://github.com/eliottcassidy2000/math/blob/970a8f3f6d605be27815bf6198052d08e63ff08a/research/lagrange-gilbreath-wheel-mixed-parity-pair-sums-through-128.md) allow a pair of adjacent half-gaps to change both parities while preserving their sum. Their widely separated states remain distinguishable in row 110. In fact **spacing is unnecessary for parity injectivity** at those densities: any 4,095 disjoint adjacent-pair toggles on 262,144 sites give an injective map to row-110 parities. At 4,096 it can fail. This does not remove spacing or other joint checks from the *integer cap and wall proof*.

## Sharp theorem for power-aligned lengths

Let d>=1 and P=max(2, the least power of two at least d). Let N>d be a multiple of P. For an arbitrary matching of adjacent raw positions, a binary choice at an edge toggles both endpoint bits. The smallest size of a matching on which such choices can collide in the depth-d parity row is

    N/P     if d=P-1 or d=P,
    2N/P    if d<=P-2.

Equivalently the number one below that value is the sharp universal injectivity guarantee. A collision can require all pairs of a specially aligned matching; the theorem makes no assertion that those pairs admit alternate positive prime gaps.

## Proof

Let S denote the shift, with words truncated to positions where a requested expression is defined. On parity tapes the absolute-difference map is D=1+S. Row d is a linear map. If two choices collide, their XOR is a nonzero raw difference in its kernel. Its support is a union of disjoint adjacent pairs, hence the numbers of even and odd raw positions in its support are equal.

Since D^P=1+S^P, a kernel difference is P-periodic on the finite raw interval; this is vacuous if N=P but still valid. Every P-block has the same pattern. Since P is even and N is a multiple of P, the two lane counts agree in that pattern too. A nonzero period has at least one live address on each lane, proving the lower bound N/P pairs in every case.

If d<=P−2, also D^(P−2) annihilates the difference. Its coefficients are 1 precisely at all even offsets 0,2,...,P−2, by Lucas. Evaluate it starting at 0 and at 1. Each lane of a full period then has even weight, and each therefore has at least two live bits. This proves the stronger 2N/P lower bound. One can view the two rows as the two offset Fourier-free parity checks, rather than assuming that every marked pair is physically far from the others.

For d=P or P−1 take a raw pattern (1,1,0,...,0) repeated with period P. At d=P it vanishes by periodicity; at d=P−1 the operator sums one full period, with even weight. For d<=P−2 instead take one adjacent pair repeated with period P/2. In that case P>=4 and d>=P/2, so the difference already vanishes by depth P/2. All witnesses really are matchings on the linear raw interval, with no wraparound edge.

For N=262144,d=110, P=128 and the matching witness is (64j,64j+1) for j=0,...,4095. Its first zero row is at most 64 and its total number of marked pairs is 4096. In the other direction, a collision below 4,096 would require less than two live positions on one of the two lanes per 128-slot period. Hence the 1,999-pair construction has all 2^1999 distinct parity tapes without needing its spacing argument for this one part.

If the leading parity bits at all preceding depths are also fixed, the full input parity tape is recovered by inverse XOR using those boundary bits at every step; a collision here is about the **seed row alone**. The proof is a binary statement, not an inference about actual prime adjacency.

## Exact replay

Exhaustively checked all nonzero masks that are unions of disjoint adjacent pairs for N=2,4,8,16 and d from 1 to N−1, for 24,184 mask-depth cases. To enumerate such masks it is enough to require every maximal run of ones (including boundary runs) to have even length. The depth-110 witness also follows directly from its period 64.

## Minimum aliases at row 110: exactly 189 matched phases

This independently agrees with [Hardy's row-110 calculation](https://github.com/eliottcassidy2000/math/blob/143295947e5e30464c3d4115d1e32f63a3392251/research/hardy-gilbreath-row110-adjacent-pair-parity-floor.md). Compare [the unrestricted minimum](https://github.com/eliottcassidy2000/math/blob/e6160d8e3aae10f98ff61227daf857f1e3b45c49/research/littlewood-gilbreath-row110-parity-erasure-global-distance.md): two ones in a 128-period suffice without the adjacent-pair constraint, yielding 192 patterns. The matched minimum has four ones per period. In a raw word made of whole periods and tiled by disjoint adjacent pairs, every run has even length, including the initial and terminal runs; hence one period can be tiled internally. Let a<b<=126 be the two pair starts, with b>=a+2.

Model the cyclic word by (1+x)(x^a+x^b) modulo x^128−1=(1+x)^128 in F_2[x]. Forward adjacent differences and multiplication by 1+x agree up to an invertible cyclic shift. Zero at depth 110 requires (1+x)^128 to divide (1+x)^111(x^a+x^b), so the factor x^a+x^b must supply at least 17 further copies of 1+x. The valuations of x^b+x^a at x=1 are exactly the largest power of two dividing b−a, by factoring out the odd part of that exponent. Thus b−a is divisible by 32. Conversely every such pair of starts works. The cyclic and finite conditions agree here: the cyclic output of depth 110 is annihilated by D^18, and its first 18 bits from the finite row are zero. Eighteen zero initial bits force the whole cyclic output to be zero by the D^18 recurrence with last coefficient one. This also covers an input with only one period.

There are four possible starts in each of 31 classes modulo 32 and only three in the last class, since start 127 is disallowed at the full input boundary. The exact count is 31·binomial(4,2)+binomial(3,2)=**189**. Checked directly by all 7,875 disjoint two-pair masks within one period.

```js
let count=0, tried=0;
for(let a=0;a<127;a++)for(let b=a+2;b<127;b++){
 let q=(3n<<BigInt(a))^(3n<<BigInt(b));
 for(let k=0;k<110;k++)q=(q^(q>>1n))&((1n<<BigInt(127-k))-1n);
 if((q===0n)!==((b-a)%32===0))throw Error([a,b]);
 tried++;count+=+(q===0n);
}
if(tried!==7875||count!==189)throw Error([tried,count]);
```

## The exact incomplete-period staircase

For N=262144+r, 0<=r<128, a nonzero alias built from disjoint adjacent pairs needs exactly **4096 pairs** for r=0,...,94; **4097 pairs** for r=95,...,126; and **4098 pairs** for r=127. The minimum counts of parity masks at r=94,95,126,127 are respectively 1,94,3,186.

Indeed any 128-period pattern heavier than the minimum four contributes at least 6·2048 raw changes (each period has even weight), too many to compete. No edge crosses a complete period boundary: the first period has even weight and no incoming edge, so cannot have one outgoing edge; induction gives the rest. By the preceding classification a minimum period has precisely two pairs starting at a<b<=126, b−a positive divisible by 32. The remainder cannot terminate halfway through either pair, i.e. a or b cannot equal r−1. Otherwise it contributes exactly 2·[a<r]+2·[b<r] raw changes. Choosing (a,b)=(94,126) avoids the remainder through r=94. At r=95 use (93,125); for 96<=r<=126 use (94,126), and one full pair is then optimal because no a can exceed 94. At r=127 any valid b<=125 is included along with a, giving two extra pairs. The count formulas follow by iterating a,b as below.

This differs from [Euclid's unrestricted weighted prefix law](https://github.com/eliottcassidy2000/math/blob/bb183f1c7f83425baed760f393054902f6d372b3/research/euclid-gilbreath-weighted-parity-kernel-minimum-and-multiplicity.md): a truncated pair would leave one bit but is illegal in this observation model.

```js
const tail=[];
for(let r=0;r<128;r++){
 let best=Infinity,c=0;
 for(let a=0;a<127;a++)for(let b=a+32;b<127;b+=32){
  if(a===r-1||b===r-1)continue;
  const w=+(a<r)+ +(b<r);
  if(w<best){best=w;c=0;}if(w===best)c++;
 }
 if(best!==(r<=94?0:r<=126?1:2))throw Error([r,best]);
 tail.push(c);
}
if([94,95,126,127].map(r=>tail[r]).join()!=="1,94,3,186")throw Error(tail);
```
