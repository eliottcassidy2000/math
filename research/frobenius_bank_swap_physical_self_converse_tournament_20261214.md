# A self-converse tournament implements the Frobenius bank swap without a vertex overhead

The [fixed-bank equivariance theorem](https://github.com/eliottcassidy2000/math/blob/71b32b5e4fae96cc431c6ec61c697ab6a3bf08d6/research/frobenius_equivariant_marked_bank_obstruction_and_exact_palettes_20261214.md) gives a symbolic swap in even residue degree. It need not be an automorphism of a directed tournament: the automorphism group of any finite tournament has odd order, since an involution would reverse the arc joining any exchanged pair. But **an order-two converse symmetry can implement the bank swap physically**, preserving the old marks and keeping the same vertex count and ordinary Hamiltonian count at every even precision. The replacement is to append two bits at a time.

## The physical converse action

Take the transitive tournament in a linear order and reverse only the arc between its first and last vertices. Its Hamiltonian paths are the sorted path and those using that reversed arc. Every path of the latter kind is uniquely encoded by the subset A of internal vertices lying before the reversed arc; both internal runs are increasing. With m internal vertices the ordinary count is therefore 1+2^m.

Reflection J of the vertex order is an anti-automorphism, including the reversed end arc. The induced action on paths actually stays inside the same tournament: reverse the path as a list and then apply J to each vertex. On subsets the formula is

`A ↦ J(internal vertices minus A).`

Use one internal central vertex as the selector, fixed by J. Its selector bit always flips. Add each further pair of internal vertices symmetrically about the center; for the pair bits (a,b), the action is (1−b,1−a). Choose the configuration 01 to embed every old marked path unchanged into the larger path inventory. This configuration is fixed by the bit action. Of the other configurations, 00 and 11 are exchanged, and 10 is fixed. Together with the selector flip, the six new configurations form **three swapped pairs of equally large banks**, not six unrelated choices. All old precision pairs are free within each new bank. At stage k each bank has size 4^(k−1). Stage zero has the sorted path and the two reversed-arc paths all marked 1.

## Every two-digit correction has an equivariant choice of six marks

Let e be even, A=W(F_(2^e)), and φ its unramified Frobenius. Use all nonzero Teichmüller units as marks. Claim that every a in A/4A can be encoded by the sum of six such marks, chosen equivariantly for φ with the fixed action of three paired swaps.

Choose one representative of each orbit of a, of size d dividing e. The fixed digits of φ^d are W₂(F_(2^d)). If d is even, the bank swaps taken d times are the identity; take all marks in that fixed subring and freely assign to banks. Two nonzero Teichmüller marks can realize any first residue digit. The remaining ideal-2 correction can be realized with two duplicated pairs: 2[x]+2[y] mod 4 realizes every even residue for x,y nonzero. This works since 2^d≥4.

If d is odd, 2d divides e. In each swapped pair take ([x],[x^(2^d)]) in the unramified quadratic extension of the fixed subring. The sum is an integral trace. Over F_(2^d) with d>1, one trace realizes any desired first digit, including zero with nonzero x. The remaining even digit is realized by two traces with x in the fixed subfield, again of the form 2[x]+2[y]. The small d=1 case also works: in W(F₄), the nonzero Teichmüller trace values are 2 and −1, the latter from the two primitive cube roots. A sum of three traces, using j copies of 2 and 3−j copies of −1, gives 3j−3, which covers every class modulo 4. The assigned tuple is fixed by the combined bank-and-Frobenius action to the d-th power, so extension around each orbit is consistent.

This local rule explicitly handles the (d=1) stabilizer; a plain difference basis mod 2 does not supply the mod-4 correction.

## Coherent marked tower and height

For any requested v in 1+2A, use the target unit u with u²/φ(u)=v from the original compiler. Such u is unique since the induced map on each graded piece of 1+2A is −φ. At stage k the old marked sum is already correct modulo 4^(k−1) (the first stage has no previous digit restriction). Decode the next correction after division by 4^(k−1), and fill the six equally sized banks with the six chosen marks. Then the enlarged sum agrees with u mod 4^k, with all earlier marked paths unchanged. The same physical path involution exchanges the banks at each stage. Selection on digit orbits makes this a Frobenius-equivariant operation on the marked sum. The sorted path stays fixed and always has mark 1.

For precision K=2k the board has **K+3 vertices**, its ordinary count is **1+2^(K+1)**, and under every complex embedding the marked sum is bounded by this ordinary count. The numerator u_K²−φ(u_K) is bounded by its square plus itself. Thus physical realization of the converse symmetry does not cost extra vertices at even precision, although the update uses six bank labels per two bits. Odd precision can be read at the next even stage. It is an actual anti-automorphism inducing a symmetry of the path inventory, not an order-two directed automorphism or a proof of any global shtuka gluing or ordinary Chan–Pak conjecture.

## Binary action replay

```js
for(let k=1;k<=8;k++){
 const m=2*k+1,full=(1<<m)-1, center=k, i=k-1,j=k+1;
 const action=x=>{let y=0;for(let v=0;v<m;v++)y|=(1^((x>>v)&1))<<(m-1-v);return y;};
 let old=0,counts=new Map();
 const bucket=x=>[x>>i&1,x>>j&1,x>>center&1].join("");
 for(let x=0;x<=full;x++){
   const a=bucket(x),b=bucket(action(x));if(action(action(x))!==x||a[2]===b[2])throw Error("action");
   if(a.slice(0,2)==="01"){old++;if(b.slice(0,2)!=="01")throw Error("embedding");continue;}
   counts.set(a,(counts.get(a)||0)+1);
 }
 if(old!==2*4**(k-1)||counts.size!==6||[...counts.values()].some(v=>v!==4**(k-1)))throw Error("banks");
}
if(new Set(Array.from({length:4},(_,j)=>(3*j-3+4)%4)).size!==4)throw Error("F4 trace");
```

Archive connections: [physical versus scalar Petersen clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-fifteen-rule90-physical-versus-scalar.md) motivated making the symbolic bank swap into an actual move; [the marked Witt register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/2026-12-14-witt-ghosts-and-vertex-marks.md) separates integral lifts from their scalar determinants; [the original one-seam compiler](https://github.com/eliottcassidy2000/math/blob/aa6ccc967ed1a8d1f10b1a45b0be354949a3b4d0/research/one_seam_linear_vertex_integral_frobenius_compiler_20261214.md) supplies the path subset encoding.
