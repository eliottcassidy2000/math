# The prime-11 wheel leaves both cap-five parity growth rates unchanged

The [joint 3·5·7 wheel](https://github.com/eliottcassidy2000/math/blob/2174c77f1306eed3ff698583315cf2c78729cac1/research/gilbreath-cap-five-joint-357-wheel-parity-growth-split.md) has exact growth bases √3 at odd widths and √(2+√2) at even widths. Adding 11 to the same translated half-gap wheel gives exactly the same two bases. The lower bounds use the old boundary words but lift their residue centers jointly; no change to the comparison signs is needed.

Use scaled prime residues (divide by 2 modulo 1155) and write c for the common translation of raw half-gaps. All residues visited must be units.

* Odd: use c=574, initial residue 463, and prefix (2,0,1,2,5,0) to reach 452. Make j odd-even pairs from the state set (452,454), returning to 452. Append (1,0,1,2,5,2,3,4,2) to end at 1018. The matrix on the two states is ((1,1),(2,2)), with Perron eigenvalue 3. Width is 15+2j.
* Even: use c=575, initial residue 29, and prefix (3,5,4,1,0) to reach 607. Make j pairs from (607,611,613,617), returning to 607. Append (5,4,1,0,2) to end at 29. The four-state matrix is the same one with Perron eigenvalue 2+√2 as in the base proof. Width is 10+2j.

These are primitive blocks, so every sufficiently large width of the appropriate parity realizes the base. The upper bounds follow by forgetting the 11 restriction. In both constructions the prefixes and suffixes are literal raw tape words from the previous wheel proof, so restoring the residue charts does not affect the boundary condition. Each paired transition passes an odd height (1,3,5) followed by an even height (0,2,4). The common shift is positive, so even a raw zero yields a positive half-gap.

## Why 11 is spare in these packets

A lift with no entropy loss can be checked without constructing the 1155-state observer. For a fixed shift c, place each old recurrent residue, and each intermediate residue used by an internal edge, on the same local chart mod 11. If those chart values together avoid one translate of zero, take that translate as the new starting residue. The exact check below includes the endpoints; it prevents the inaccessible-maximizer problem from resurfacing in the lifted component.

```js
const P=1155, g=(a,b)=>b?g(b,a%b):a;
function walk(c,s,T){
 for(const t of T){
  s=(s+c+t)%P;
  if(g(s,P)!==1)return -1;
 }
 return s;
}
for(const [c,s,L,B,R,end,expected] of [
 [574,463,[2,0,1,2,5,0],[452,454],[1,0,1,2,5,2,3,4,2],1018,"1,1,2,2"],
 [575,29,[3,5,4,1,0],[607,611,613,617],[5,4,1,0,2],29,"1,1,0,0,1,2,1,0,0,1,2,1,0,0,1,1"]
]){
 if(g(s,P)!==1||walk(c,s,L)!==B[0]||walk(c,B[0],R)!==end)throw Error("seam");
 const M=B.map(a=>B.map(b=>[1,3,5].flatMap(x=>[0,2,4].map(y=>walk(c,a,[x,y]))).filter(t=>t===b).length));
 if(String(M)!==expected)throw Error(M);
}
```

The exact transfer states are an example of separating a return profile from the choice of compatible seam, as in the [Frobenius clock](https://github.com/eliottcassidy2000/math/blob/0281ab6cffd0e5c451c53aa2e4b29258b819d91b/research/witt-quinary-graded-corner-base-change-spectrum.md). This counts admissible tapes under finite wheels, not consecutive-prime blocks.
