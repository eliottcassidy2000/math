# Rule 30: the third post-return rim bit has a six-bit even-block summary

Extend [Gauss's ordered-parity second bit](https://github.com/eliottcassidy2000/math/commit/db559d6ace2c65c1b337cb5a3e44c26c149f10ae). This concerns the right-moving edge of the single-live-cell orbit, not the fixed center. The third bit can be computed in three live bits when the endpoint marks are already known. If streaming blocks must be summarized **before** those marks are known, an even-length block needs exactly six bits in the unrestricted transducer model.

Use Gauss's notation, with B,C,D,E the four columns j−1,j,j+1,j+2 of the first phase 0≤t<T. Prefix return means δC=1. For the two half-phase differences set z=δD and w=δE. Use F2 arithmetic throughout and write v for the accumulator for the third output bit. The recurrence is
```
initial: z=D_T, w=E_T, v=0
per t:   v ← v + w(1+D_t) + z(1+E_t) + wz
         w ← w + 1+D_t+z C_t
         z ← z + 1+B_t
```
Use old values in each update. Indeed the increment to v is OR(E+w,D+z)+OR(E,D). The increments to the first two differences are exactly Gauss's. At time T the first two bits past j in the doubled row are z_final+D_T and w_final+E_T; the third is v_final. This subtracts the original phase's terminal column as well as its initial mark; the two phase increments give the doubled-row bit. Conditional on the first two outputs both vanishing, the third bit tests a jump of exactly three.

## Composable packet (even length: six bits)

Any block acts on an incoming triple by
```
 z' = z+a
 w' = w+bz+c
 v' = v+d wz+e w+f z+g.
```
The coefficient d is the block-length parity. Thus for known even blocks the other six bits are sufficient, independent of block length. For a single symbol the coefficients are (1+B,C,1+D,1,1+D,1+E,0). To concatenate this packet (lowercase) with a second (uppercase), use
```
 (a+A, b+B, c+C+Ba, d+D, e+E+Da,
  f+F+Eb+D[b(1+a)+c], g+G+Ec+Fa+Dac).
```
Direct substitution gives associativity, because these are actions on the same marked incoming state. This is an ordered representation; swapping two blocks is not licensed by knowing the occupation counts of both blocks.

For unrestricted 4-bit symbols, the two-letter products of the 16 letters already give all 64 even actions. Every even block length ≥2 can realize them by padding with a length-two identity (repeat the action z'=z,w'=w,v'=v+wz). The six coordinates are distinguishable from the full action on the incoming triple, so any exact composable representation of an even block acting on arbitrary incoming marks requires at least six bits. The proof does not claim an optimal encoding restricted to the actual singleton Rule 30 phase words.

```js
const letters=Array.from({length:16},(_,i)=>[i&1,(i>>1)&1,(i>>2)&1,1,(i>>2)&1,(i>>3)&1,0]);
const comp=([a,b,c,d,e,f,g],[A,B,C,D,E,F,G])=>[
 a^A,b^B,c^C^(B&a),d^D,e^E^(D&a),
 f^F^(E&b)^(D&((b&(1^a))^c)),g^G^(E&c)^(F&a)^(D&a&c)];
if(new Set(letters.flatMap(x=>letters.map(y=>comp(x,y).join("")))).size!==64)throw Error("even packet");
```

## An actual-rim alias and its scope

At T=256 and T=262144, the four occupation parities (B,C,D,E) both equal (1,1,0,1), the endpoint pair (D_T,E_T) equals (0,0), the odd-phase parity of C equals 1, and Gauss's ordered parity in B,C equals 0. The first two outputs are (1,1) in both, but the third bit is 0 at 256 and 1 at 262144. Both jumps equal one, so this is an alias for a **third output bit**, not a witness of jump length three. Directly checked powers of two through this range contain no dyadic jump three; that limited check does not exclude such jumps at larger horizons.

A replay can keep 64 low sheared columns in an integer S, start S=1, and iterate S←(S XOR ((S<<1) OR (S<<2))) mod 2⁶⁴. The first nonzero bit of S(T) XOR 1 gives j. Store the phase bits for the four named columns, initialize with their endpoint marks at T, and apply the recurrence; compare with bits j+1,j+2,j+3 of S(2T). This uses the same exact rim convention as Gauss.

The packet is a concrete instance of [four-site ordered comparison](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) and the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): a usable summary must act on an incoming state, not merely predict the answer from one zero initialization. In contrast with the [tree posterior merge](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md), the ordering here is physical time and the symbol choices need not be independent. Nothing in this argument concerns Rule 30's center column.
