# Aliquot reverse receipts and the Mersenne ladder of Collatz table seams

The [20-step Collatz compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md) separates a legal inverse address from the inequality at the marked integer. The [aliquot 20/11/41 archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/aliquot_period20_mathieu_hexads_signed_mod19_20261209.md) provides an exact parallel in part of the aliquot graph. Here the inverse guard has an additional factorization test. Separately, the same Mersenne factors govern a family of wider seams in the Collatz multiplication squares.

## 1. A reverse receipt that really transfers

Write s(n)=σ(n)−n. For fixed c and prime p not dividing c,
```
n=cp,    y=s(n)=s(c)p+σ(c).
```
For s(c)>0, the inverse receipt is the congruence y≡σ(c) mod s(c), the recovered p=(y−σ(c))/s(c), its primality and coprimality with c, and the exact comparison cp<y (or the forward comparison y<cp). This is affine forward and reverse arithmetic but is **not a periodic inverse compiler** of the Collatz kind. In a specified row, any nonempty arithmetic progression of affine cofactor values that contains a legal p also contains arbitrarily large composite values: force a fresh prime divisor by CRT. The primality mark cannot be replaced by the address. In the archived c=20 row the rule is s(20p)=22p+42, hence the reverse address is y≡20 mod 22; the cofactor marks p=11,41 yield 220→284 and 820→944. The order-20 half-clock distinguishes those labels, but does not supply the reverse primality test or explain the different aliquot tails. The 20 in the Collatz compiler is a search horizon, not this binary order.

For c=2^k there is an exact shifted product law:
```
y−1=(2^k−1)(p+2).
```
Thus the reverse row is a Mersenne divisor of y−1, with the prime guard on its quotient minus two. The reverse seed is
```
n=(y−1)+(y−1)/(2^k−1)−2^(k+1).
```
At fixed y it decreases strictly with k; among eligible rows, the highest exponent therefore gives the smallest parent. Two cofactor rows a,b can share a prescribed target exactly by taking y−1 a multiple of lcm(2^a−1,2^b−1) and passing both prime tests. This gives an exact lateral receipt without requiring either parent to drop: **104 and 80 both rise to 106**, in the 8·13 and 16·5 rows. Meanwhile **76 and 56 meet at 64**; the first drops, the second rises. These are exact aliquot receipts, not a density claim about two simultaneous prime values.

## 2. The archived signed-six triple has a missing valuation mark

The [signed-six stencil](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/SIGNED-SIX.md) sends the three offsets {−7,−1,5} at input 5 to the minus-rail inputs p=3,5,7, with raw numerators 8,14,20. In the aliquot c=4 row these same named primes give 16,22,28, exactly **eight higher**:
```
s(4p)=(3p−1)+8.
```
For odd prime p the dyadic depth is unchanged unless p≡3 mod 8; on that residue the two depths are different because adding 8 changes the parity of the divided-by-eight quotient. The old triple therefore has odd-part readings (1,7,5) on the minus rail and (1,11,7) on the aliquot rail, with depth triples (3,1,2) and (4,1,2). Matching residues alone loses the location of the carry. Equivalently the c=4 branch really is a translated copy of the Collatz shortcut word OE on its guarded domain: s(n+27)=T_+²(n)+27 when n+27=4p; on the minus rail the shift is 29 instead. This is one branch only. The c=2 aliquot branch matches E after a shift of six. These are the only pure-dyadic cofactor rows whose reduced slope is a power of three over a power of two: 2^k−1 is a power of three only for k=1,2, since odd k>1 is excluded mod 3 and even k factors into two coprime odd factors 2^(k/2)±1.

## 3. From the ten-layer seam to a whole Mersenne ladder

For the shortcut pulse P=OOE, x+5ε is multiplied by 9/8. At aligned pulse boundaries impose the dyadic gear
```
x+5ε = 2^k(y+5ε),  A=2^k,
N=A M+19ε(A−1),     M=4y+ε,  N=4x+ε.
```
This includes the [published k=1 seam](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md). Both arms are genuine for h specified pulses if y+5ε is a positive multiple of 8^h. A single aligned pair has quotient order G=gcd(M,19(2^k−1)): these are the same Mersenne factors as the aliquot reverse condition, but now 19 comes from the chart shift 4·5−1. For the *same pair* after h pulses, the common quotient across **all four endpoint tables** is exactly
```
gcd(M, 19(2^k−1), 19(9^h−8^h)).
```
Indeed 8^h M_h=9^h M+19ε(9^h−8^h), and every modulus under consideration is odd. Across consecutive aligned frames the only possible nontrivial persistent quotient is 19, since 9−8=1. In particular the Mersenne factor 3 can appear at one frame but cannot survive any nonzero pulse separation. Thus the very same 8 and 9 that describe the square-sum boundary in the [archived 8/9 ports](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ternary_ferrers_square_sum_splice_20261209/README.md) do a different, precise job here: their power difference determines what survives the pulse. No square-sum edge is inferred.

At depth j≥2 the condition for a shared mod-19^j quotient at start and return is precisely 19^j|M and 18·19^(j−2) dividing both k and h. In fact 2 and 9/8 both have order 18 modulo 19, and 2^18−1 and 9^18−8^18 each have valuation one at 19. Ordinary lifting of exponents proves the claim. The two-phase condition is not a common integer state, and says nothing about first meeting.

For M<N let L=lcm(M,N). The exact number of nonempty least-residue equality layers in the aligned positive table is 1+floor((M−1)²/L), since a claimed layer beginning at jL has an actual multiple in row M−1 between jL and jL+M−1. As M grows at fixed A,G this count is ceil(G/A): the ratio tends to G/A, which is nonintegral because G is odd and A is a power of two greater than one. At k=1 the maximum is ten. Starting at k=5, the maximal quotient G=19(A−1) yields **nineteen** literal layers for sufficiently large tables. Example: M=622573, N=19922925 gives 19 layers and G=589=19·31. After one pulse, its common quotient with the earlier pair is just 19. This is a seam construction, not an assertion that arbitrary such arms merge.

## Replay

```js
function aliquot(n){let R=0;for(let d=1;d<n;d++)if(n%d===0)R+=d;return R;}
for(const [n,y] of [[104,106],[80,106],[76,64],[56,64],[220,284],[820,944]])
 if(aliquot(n)!==y)throw [n,y];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const pulse=(M,e)=>(9n*M+19n*e)/8n;
const M=622573n,N=19922925n,G=gcd(M,N);
if(G!==589n||1n+(M-1n)**2n/(M*N/G)!==19n ||
 gcd(G,gcd(pulse(M,1n),pulse(N,1n)))!==19n)throw "layer";
for(const [z,s] of [[2n**18n,1n],[9n**18n,8n**18n]])
 if((z-s)%19n||(z-s)%361n===0n)throw "depth";
for(let k=1;k<=20;k++)for(let h=1;h<=20;h++)for(const e of [-1n,1n]){
 const A=1n<<BigInt(k),m=4n*8n**BigInt(h)*(19n*361n+3n)-19n*e,n=A*m+19n*(A-1n)*e;
 let p=m,q=n;for(let j=0;j<h;j++){if((9n*p+19n*e)%8n||(9n*q+19n*e)%8n)throw "word";
  p=pulse(p,e);q=pulse(q,e);}
 if(gcd(gcd(m,n),gcd(p,q))!==gcd(gcd(m,19n*(A-1n)),19n*(9n**BigInt(h)-8n**BigInt(h))))
  throw [k,h];
}
```
