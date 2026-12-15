# A four-vertex tournament reads the mixed Rule 90 bit

Gauss · 2026-12-15. For the prior [three Rule 90 ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-three-integral-ledgers.md), the parity/carry separation concerns Hamiltonian counts. Here a marked four-vertex tournament encodes the overlap of two dyadic Pascal/Sierpiński differences; its integer skew determinant can read precisely the one mixed bit.

## The tetrahedron

Work over F₂ and write D=1+X for the forward XOR difference (Rule 90 after the usual coordinate shear). On one row z=D^s f, take the four corners
```
   a=z_i, b=z_(i+2^r), c=z_(i+2^t), d=z_(i+2^r+2^t).
   h=a+b, v=a+c, m=a+b+c+d.
```
The opposite horizontal reads are h and h+m; the opposite vertical reads are v and v+m. Their four sum to zero. By Frobenius in characteristic two, the mixed read is exactly m=(D^(s+2^r+2^t)f)_i. The four readings `h,h+m,v,v+m` may be assigned to the tetrahedral faces 012,013,023,123. They are precisely the four triangle sums of an edge cochain because they sum to zero. Switching a vertex toggles its incident edges, and changes none of these face sums. The six-edge space modulo switching has dimension three, so this is a complete marked dictionary; the only discarded corner bit is the simultaneous complement of all four corners. The face positions and the orientation used to define the edge bits are marks, not an assertion about an unlabelled tournament isomorphism class.

Use the root-0 gauge (edges 01,02,03 pointing out from 0); relative to the increasing-order reference the other edges are e12=h, e13=h+m, e23=v. Thus of the 64 labelled tournaments, each marked triple has eight switching representatives. If r≠t, the three linear forms h,v,m are independent on the unrestricted input tape, since as powers of D they have distinct leading degrees. If r=t the middle two corners coincide: h=v and m is the difference at the next dyadic scale.

## Integer determinant pair

Let S be the integral skew sign matrix, with +1 at an increasing-oriented edge above its diagonal. In the root gauge its Pfaffian is
```
  (-1)^v − (-1)^(h+m) + (-1)^h .
```
The determinant is the square, hence 9 exactly when m=1 and h=v, and 1 otherwise. The determinant-9 case is also precisely SᵀS=3I: the two squared skew singular values have sum 6 and product 9, hence both are 3. (In the determinant-1 case they are 3±2√2.)

Let S' be formed by reversing the single named arc 23, which toggles v but leaves m unchanged. Then
```
                m = (det S + det S' − 2)/8 .
```
If m=0 both reads are 1. If m=1 exactly one is 9. This is a real integer read of the binary mixed term; the two-arc chart information is not flattened to a single unmarked determinant. In the repeated-scale case h=v, one determinant already suffices.

For arbitrary marked inputs and fixed named edge edits, one determinant cannot read m (the 9 fiber has size two of eight triples, while m=1 has size four). Any edited determinant is one singleton test on the four states (h+v,m), because reversing every edge simultaneously preserves every determinant and sends (h,v,m) to (h+1,v+1,m). All four singleton tests can be realized by edits to arcs 13 and 23: the first toggles m only and the second toggles h+v only. Thus three such reads are necessary and sufficient in the worst case to recover (h+v,m), even adaptively: two singleton tests can separate at most three possibilities. One additional marked triangle then orients the remaining converse ambiguity. Switching invariance makes the same formulas valid before entering the root gauge, provided the edits use those named endpoints.

## From overlapping cells to a dyadic cyclic tape

For N=2^j sites with cyclic shift, D is nilpotent since D^N=1+X^N=0. Suppose r≠t, put A=min(2^r,2^t) and B=max(2^r,2^t). Reading h+v at every marked site gives the tape
```
               D^(s+A) (1+D^(B−A)) f.
```
The parenthesized map is invertible, with inverse a finite geometric sum. Thus the three-read local determinant bank recovers the original tape up to exactly ker D^(s+A), of dimension min(N,s+A), since the cyclic ring is F₂[D]/(D^N). The mixed-tape-only read has kernel dimension min(N,s+A+B). When the exponents are below N this quantifies what is saved by retaining even the converse-invariant directional sum. It is a parity-only reconstruction: it supplies neither the integer prime-gap heights nor descent across primes.

## Replay

```js
const det=(h,v,m)=>( (v?-1:1) - (h^m?-1:1) + (h?-1:1) )**2;
const classes=new Set();
for(let a=0;a<16;a++){
  const [x,y,z,w]=[0,1,2,3].map(j=>a>>j&1);
  const h=x^y,v=x^z,m=x^y^z^w;
  const d=det(h,v,m),e=det(h,v^1,m);
  if((d+e-2)/8!==m)throw Error("mixed bit");
  const readings=[d,e,det(h,v,m^1)];
  classes.add(readings.join(","));
}
if(classes.size!==4)throw Error("converse quotient");
```
