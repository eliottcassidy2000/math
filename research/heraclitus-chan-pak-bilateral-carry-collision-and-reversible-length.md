# A marked Chan–Pak tower can forget where its growth happened

Start with [Hadamard's 41/43 seed and bilateral moves](https://github.com/eliottcassidy2000/math/blob/76dbda768c2dce81062146f1e911d59836532f19/research/hadamard-chan-pak-bilateral-tower-persistent-count-windows.md). Write a word by its chronological right bit string and left bit string. An R move and an L move commute even on the labeled extension up to naming the new vertices by their shore and rank: every new left vertex points to every new right vertex, independently of the exceptional contact with the old marked vertex.

Let A and B be the integers encoded by the right and left strings, with their earliest bits least significant; r,l are the lengths. For the state (H,I,O,W,E,S,P) of the source, the final registers are
```
I' = 2^r (I+WB) - P rev_r(A)
O' = 2^l (O+WA) - P rev_l(B)
W' = 2^(r+l)W,  P'=P.
H' = H + F(A,r;I,E,P) + F(B,l;O,S,P) + WAB.
```
Here rev reverses exactly the indicated number of bits, and F is the one-shore gain: at bit b, add b(J-D), then put J=2J-bP and D=bP. The ending registers E',S' are the last bits times P, or their old values when their strings are empty. The recurrence proves the first two lines by unrolling. For the last line, each chosen right bit i and chosen left bit j contributes W 2^(i+j) exactly once: at whichever of those two moves comes second.

For every fixed split r,l, the full carry determines both shore strings, since P is odd and the first two equations modulo 2^r and 2^l recover the reversed bit strings. The count W' fixes the total length, **not** the split. Thus the missing item is exactly an allocation of at most r+l+1 possibilities, not an arbitrary hidden bit tape.

For the original 41 seed with carry (78,57,120,6,9,15), the first split collision is at length six:
```
r   l   A   B   H'
1   5   0   9   485
5   1   6   0   479
carry: (2316,1554,7680,0,0,15)
```
At length ten there is a three-way collision:
```
r   l   A    B    H'
1   9   0  137   6701
5   5   6    8   6695
9   1 103    0   6689
carry: (33036,24834,122880,0,0,15)
```
The 43 seed adds 2 at each entry with the very same carry. That yields six different counts which continue to agree in carry under every common future word. It does **not** yield four consecutive odd counts, and in fact no word from either seed can: all six carry coordinates are multiples of 3 and stay so forever, while the two H residues modulo 3 are 2 and 1. Every three consecutive odds meet the missing residue.

Unlike serial joining, this creates new count choices from different growth words without multiplying an old gap by a deletion count. The reversible register is the carry **with the split**. This precise form of marked reversibility does not settle the [Chan–Pak spectrum conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Replay
```js
function side(a,n,I,E,P){
 let h=0;for(let i=0;i<n;i++){const b=(a>>i)&1;h+=b*(I-E);I=2*I-b*P;E=b*P;}
 return [h,I,E];
}
function read(n,r,a,b){
 const l=n-r,[h,i,e]=side(a,r,78,6,15),[g,o,s]=side(b,l,57,9,15);
 return [41+h+g+120*a*b,[i+2**r*120*b,o+2**l*120*a,2**n*120,e,s,15].join()];
}
for(let n=0;n<=5;n++){
 const seen=new Set;
 for(let r=0;r<=n;r++)for(let a=0;a<2**r;a++)for(let b=0;b<2**(n-r);b++){
  const [,c]=read(n,r,a,b);if(seen.has(c))throw Error('early split collision');seen.add(c);
 }
}
for(const [n,r,a,b,H,C] of [
 [6,1,0,9,485,'2316,1554,7680,0,0,15'],
 [6,5,6,0,479,'2316,1554,7680,0,0,15'],
 [10,1,0,137,6701,'33036,24834,122880,0,0,15'],
 [10,5,6,8,6695,'33036,24834,122880,0,0,15'],
 [10,9,103,0,6689,'33036,24834,122880,0,0,15']
])if(String(read(n,r,a,b))!==H+','+C)throw Error('collision check');
```
