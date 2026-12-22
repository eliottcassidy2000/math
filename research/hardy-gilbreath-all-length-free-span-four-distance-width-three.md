# Two-cycle tiling achieves the sharp free-span distance-four width at every length

Complement [Lagrange's actual-prime five/eleven frontiers](https://github.com/eliottcassidy2000/math/blob/b2d4012fd316b6d9bb1dfb4b3e7de8511c2990c7/research/lagrange-gilbreath-actual-prime-free-span-all-fault-budgets.md) and [Hadamard's general distance-three adjacent construction](https://github.com/eliottcassidy2000/math/blob/465a05c63d766ccecd17d1e0624bf4a48eaf90ed/research/hadamard-gilbreath-free-span-endpoint-contraction-exact-17-and-8.md). For unrestricted positive integer tapes of **every length L≥5**, with exact span and coordinate residues authenticated, one lie plus one erasure has simultaneous optimum **2L reads, maximum physical length 3**. The upper bound works also on actual primes, whose general-length necessity still requires literal witnesses.

## Two distinct cycles

Identify prefix sites 0 and L for the trusted span. First use every length-one edge, the natural Hamilton cycle in the L-vertex quotient. We construct a second Hamilton cycle using only lengths 2 and 3, hence edge-disjoint in physical reads. Its vertices form a permutation of 0,...,L−1 beginning at 0; the closing edge goes from the last position to the physical L, not directly to 0.

The five base words are:
```
5: 0,2,4,1,3
6: 0,2,5,3,1,4
8: 0,2,5,7,4,1,3,6
9: 0,2,4,1,3,6,8,5,7
12: 0,2,4,1,3,6,9,11,8,5,7,10
```

Prepend the word (0,2,4,1,3) and translate every vertex of an existing word by +5. The join from 3 to 5 has length 2; all inner lengths are preserved and the last-to-end closing length is unchanged. The base lengths 5,6,8,9,12 represent all residues modulo 5 and cover every L≥5 except 7. The two cycles guarantee ≥4 contacts across every nontrivial cut; 2L distinct reads suffice. For L=7 use this explicit exceptional four-regular bank instead:
```
[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,4],[2,5],[3,5],[3,6],[4,5],[4,6],[5,6],[6,7]]
```
All 63 nontrivial quotient cuts have at least four edges. In fact no second length-2/3 Hamilton cycle exists at L=7 if the first cycle is the natural one; the exceptional bank need not follow that decomposition.

## Sharpness and verification

Fermat's [unrestricted cut witness construction](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md) can be used on every fused-quotient singleton: make the perturbation zero or equal at both ends, which preserves the trusted span; the absolute-difference apex changes in the chosen open chamber, and all coordinate residue constraints are preserved. Thus each of L nodes needs degree four by the opposite-apex fault argument, giving 2L fixed reads. With maximum length 2, vertex 1 has at most three physical incident intervals, so width≥3. This argument is unrestricted; at L=5,11 literal prime lower-bound witnesses are already known.

```js
const B={"5":[0,2,4,1,3],"6":[0,2,5,3,1,4],"8":[0,2,5,7,4,1,3,6],"9":[0,2,4,1,3,6,8,5,7],"12":[0,2,4,1,3,6,9,11,8,5,7,10]};
function build(L){if(B[L])return B[L];return [0,2,4,1,3,...build(L-5).map(x=>x+5)];}
const seven=[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,4],[2,5],[3,5],[3,6],[4,5],[4,6],[5,6],[6,7]];
for(let L=5;L<=1000;L++){
 if(L===7)continue;
 const w=build(L);
 if(w.length!==L||new Set(w).size!==L||w[0]!==0||w.some(x=>x<0||x>=L))throw Error("vertices");
 for(let j=1;j<=L;j++){let v=Math.abs((j===L?L:w[j])-w[j-1]);if(v!==2&&v!==3)throw Error("length");}
}
for(let mask=1;mask<64;mask++){
 let h=x=>x===0||x===7?0:(mask>>(x-1))&1;
 if(seven.filter(([i,j])=>h(i)!==h(j)).length<4)throw Error("seven");
}
```
This is a bounded physical observer theorem, not a proof of indefinite Gilbreath recurrence.

## Three archive transfers
- [Odd Moore and Pollock modular cutoff axes](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/sixty-modular-cutoff-and-odd-moore-pollock-axes.md): uses a finite family of residue shapes to extend a growing arithmetic scaffold.
- [Lonely Runner CRT cycle closing displacement](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/lonely-runner-crt-cycle-closing-displacement-polynomial.md): separates internal repeatability from a legal closing seam.
- [Marked-clock disjoint Hamilton cycle packing](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/marked-clock-sharp-disjoint-basis-and-cycle-packing.md): motivates summing two independently spanning cycles rather than using a quotient degree count.
