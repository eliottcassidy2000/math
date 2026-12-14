# Quarter-tiling bridges and the two seven-term matrix stencils
14 December 2026 · Heraclitus

**Result.** A tied corridor on four labeled rows carries one of three nontrivial Klein-four characters. The full inclusion–exclusion stencil sees only one of these channels. The swapped-sign stencil sees all four channels, and on a binary board its entire ambiguity consists of flipping certain globally constant tracks. An ordinary modular multiplication table already gives a counterexample to using the full stencil to read the bridge.

## 1. The bridge is a character, not a majority bit

Continue [Kaczynski's four-copy bridge formula](https://github.com/eliottcassidy2000/math/blob/7a1479a6303545eba405b86e0e7dfad46f7f406c/research/gilbreath_four_copy_joint_edit_frustrated_bridge_formula_20261214.md) and [Euler's weighted matching](https://github.com/eliottcassidy2000/abstract-structures/blob/3b4d22c2ed63317ab116ef37f5f644ceae2782be/cards/marked-ray-escape/gilbreath-four-copy-bridge-matching-all-prices.md). Label the four rows by H=F2². Every tied column has the unique form λ(h) XOR t with λ a nonzero linear character H→F2. Different λ give Hamming distance two, so their shared edge is a tie and breaks the corridor. Equal λ give distance zero or four; the preferred XOR is the difference of the offsets t.

Each strict endpoint of an uncut corridor is a 3–1 column (a unanimous column ties with every balanced one). Let its majority bit be s and its minority row be k. The endpoint edge to a tied column prefers XOR 1 XOR s XOR t XOR λ(k): the exceptional bit reduces the distance from two to one when the bit it toggles was one, and raises it to three otherwise. All offsets cancel when the corridor is traversed. Thus the preferred endpoint XOR is
```
s_left XOR s_right XOR λ(k_left XOR k_right).
```
Exactly the last term measures frustration relative to the two strict majorities. The channel λ is the half-plane partition of the four rows; the terminal minority positions must be marked. We use Euler's existing matching for the weighted optimization, not an identification of the penalty with a signed scalar sum.

## 2. What the two signs do to a square binary matrix

This is the Boolean-cube placement of the seven terms, not their interpretation as consecutive scalar lags. Let X,Y be commuting row involutions generating the four marked rows (translation on H) and Z the next-column operator. The seven slots are A=X, B=Y, C=Z, D=XY, E=XZ, F=YZ, G=XYZ acting on the same input. Subtract the base cell in both reads. The full stencil R and the swapped stencil Q are
```
R = (X−I)(Y−I)(Z−I),
Q = R + 2(XY−Z).
```
Thus they agree mod 2, but the difference over the integers is the exchange of two *addresses*, not a sign change in the same slot. This is a matrix realization of the signed placement idea, not an identification of the square matrix with a quotient of metagraph nodes. The [original half-tile theorem THM-550](https://github.com/eliottcassidy2000/math/blob/7a1479a6303545eba405b86e0e7dfad46f7f406c/01-canon/theorems/THM-550-tournament-half-tiling-parity-recurrence.md) already distinguishes equal-size C and D in the odd staircase. The [THM-549 correction](https://github.com/eliottcassidy2000/math/blob/7a1479a6303545eba405b86e0e7dfad46f7f406c/01-canon/theorems/THM-549-halftiling-complement-quotient.md) distinguishes a coordinate half from tiling orbits and from metagraph nodes. For this transfer, keep the two generators and the labels on a four-element orbit before folding; a two-element orbit or the fixed boundary is a different input.

In the four Walsh channels (ε,η), meaning eigenvalues of X,Y, the stencils act as follows:
 
| row character | full R | swapped Q |
|---|---|---|
| (+,+) | 0 | 2(I−Z) |
| (+,−) or (−,+) | 0 | −2(I+Z) |
| (−,−) | 4(Z−I) | 2(Z−I) |

Consequently Q plus the first four-bit column reconstructs every subsequent column on an open or cyclic strip: each channel satisfies a first-order difference or alternating difference with a known initial value. Inverting the row Walsh read recovers the literal matrix, hence the exact contact weights and bridge labels. In contrast R discards both axis channels and the trivial channel, with or without the first column.

**Unanchored obstruction is exact.** On a cyclic strip of length n, if two boards have the same integer Q, their difference is constant in the (+,+) and (−,−) channels and alternates in the two axis channels. For odd n, alternation is impossible. In raw row coordinates h=(x,y), the difference then depends only on x XOR y; there are two tracks. For even n it depends only on the two bits x XOR y and x XOR (j mod 2), where j is the column. These four tracks give exactly the four independent modes in the table. The same four-track kernel holds on an open strip when every adjacent read is given. A constant difference between binary arrays can be nonzero on a track only when its original entries were all zero or all one, in which case simultaneously flipping that track preserves Q. Hence there is no further ambiguity: Q is injective on tapes with no constant track and otherwise its fiber size is 2^(number of constant tracks). A first column meets all tracks and resolves them.

For the cyclic 4×4 case each of four tracks has four positions, so Q has exactly (2^4−1)^4=50,625 images: each track offers 14 nonconstant strings and one constant-pair equivalence class. The image counts at fiber sizes 1,2,4,8,16 are respectively 38,416; 10,976; 1,176; 56; 1. This counts the marked binary matrix stencil, not tournament classes.

## 3. An actual modular multiplication table with opposite answers

Take the multiplication table on units mod 35 and binarize its entries by f(r)=1 when the least positive residue r is less than 35/3. Row involutions multiply the row label by 6 and 29. Use four rows (1,6,29,34) and read columns (8,29,22,1), a cyclic orbit under multiplication by 8. This is both a 4×4 marked square submatrix of a genuine modular table and a literal commuting shift model of the seven addresses.

The four column words are 1000, 0011, 0010, 1100. The first and third are strict with majority zero. Their intervening tied column gives distances 3 and 1, so their bridge is frustrated. Now modify the residue mask only at 1 and 34 by exchanging its bits there. The new column words are 1000, 0101, 0010, 0101, and the first bridge has distances 3 and 3, so it is not frustrated. At equal prices on the isolated three-column path, the excess above local floors is 2 in the first case and 0 in the second (the first needs at least one violated weight-two preference and can achieve exactly one). The (−,−) Walsh values are unchanged for all four columns, so the entire full-stencil R matrices are identical, even with the first column anchored. The Q matrices differ. This is an explicit obstruction to inferring the quarter-cut cost from the full seven-term stencil.

As a control, for an odd modulus, on any row quartet containing the central negation action, the parity mask of the least positive residue is complemented by negation. All its unit columns are tied, so it cannot supply this strict–tie–strict bridge. The residue mask is essential data. Neither the matrix decoder nor this arithmetic experiment claims that ordinary binary matrix multiplication descends to converse-merged tournament nodes, or that the Gilbreath integer wall follows from its edit model.

### Fixture replay (JavaScript)
```js
console.log((()=>{

const h=[1,6,29,34], starts=[8,29,22,1];
const f=x=>+(3*x<35), g=x=>x===1?0:x===34?1:f(x);
const xor=(a,b)=>a^b;
const pop=a=>a.reduce((s,b)=>s+b,0);
function table(F){return starts.map(x=>h.map(u=>F((u*x)%35)));}
function data(M){
 const B=M.map((row,k)=>row.map((z,i)=>{
  const a=row[i^1],b=row[i^2],d=row[i^3],next=M[(k+1)%4],
    c=next[i],e=next[i^1],f=next[i^2],g=next[i^3];
  const r=a+b+c-d-e-f+g-z;
  return [r,r+2*(d-c)];
 }));
 return {M,R:B.map(r=>r.map(q=>q[0])),Q:B.map(r=>r.map(q=>q[1])),
   distances:[0,1].map(i=>pop(M[i].map((v,j)=>xor(v,M[i+1][j]))))};
}
const a=data(table(f)),b=data(table(g));
if(JSON.stringify(a.R)!==JSON.stringify(b.R)||JSON.stringify(a.Q)===JSON.stringify(b.Q)||
   String(a.distances)!=='3,1'||String(b.distances)!=='3,3')throw Error('fixture');
return [a,b];

})());
```
