# The next Gilbreath digit has a three-part certificate obstruction

The [mod-16 interaction ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) and [all-layer matching formula](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md) use one known vector of even sources and independent frozen comparisons. At modulus 32 the analogous minimum individual-read certificate is a cover of pairs and triples, not just a matching. The triples not subsumed by a pair have a prescribed three-part structure.

Subtract the flat term and divide by four, giving a polynomial modulo eight. For \(g<h<k\) in backward order, its quadratic coefficient is \(2P_gB_{gh}S_h\) and its cubic coefficient is \(-4P_gB_{gh}B_{hk}S_k\). Here \(P\) is the Pascal prefix, \(B\) the binomial bridge, and \(S\) the vector of sourced suffixes, with the same conventions as in the mod-16 ledger. The degree truncation follows by expanding factors \(1-2m_g\) along paths from an even source.

At an arbitrary supplied board translate the bits so that zero means no flip. Every nonzero support in the translated polynomial must be hit by a certificate, by uniqueness of the multilinear expansion on Boolean inputs over \(\mathbf Z/8\). In particular read every nonzero singleton. A shift leaves parity of the quadratic factor after division by two unchanged, and parity of the cubic factor after division by four unchanged; the added terms in a pair coefficient are multiples of four.

On a surviving triple \(g<h<k\), \(P_g\) must be odd and \(S_k\) must have an odd coordinate. Reading the forced singletons has already removed every gate with both properties, since its linear coefficient is odd in some coordinate. If the middle \(h\) has odd prefix then \(h,k\) form a nonzero pair, since \(B_{hk}\) is odd. If its suffix has any odd coordinate then \(g,h\) form a nonzero pair, since \(B_{gh}\) is odd. Hence, after keeping all pair constraints and deleting triples containing an active pair, **every remaining triple runs from an odd-prefix/even-suffix sender, through an even-prefix/even-suffix gate, to an even-prefix/odd-suffix receiver.** Pairs are not asserted to remain bipartite at this precision; a pair can first appear from an even part of its coefficient or an assigned triple.

## Strict counterexample to pair-only certificates at depth thirteen

Choose \(N=13\), a sole source \(w_5=1\) in the flat gauge, and move only \(g=(1,0),h=(4,3),k=(10,3)\) from the all-flat board. Their prefix coefficients are \(1,4,120\), their suffix coefficients are \(792,36,3\), and the bridges \(B_{gh},B_{hk},B_{gk}\) are \(1,1,84\). The three linear products \(792,144,360\) vanish modulo eight, and the three pair products \(36,12,252\) vanish modulo four. The triple product is odd. Thus any change of at most two of these gates leaves the full signed answer equal to 14 modulo 32, while changing all three gives 30. This is a physical signed path expansion for a frozen named source, not a claimed consecutive-prime cone.

Independent integer replay, using Pascal propagation rather than the coefficients above:

```js
const out=[];
for(let mask=0;mask<8;mask++){
 let c=[1];
 for(let a=0;a<13;a++){
   const d=Array(a+2).fill(0);
   for(let j=0;j<=a;j++){
     const k=[[1,0],[4,3],[10,3]].findIndex(t=>t[0]===a&&t[1]===j);
     const s=k>=0&&(mask>>k&1)?-1:1;
     d[j]+=s*c[j];d[j+1]+=s*c[j];
   }
   c=d;
 }
 out.push(((2*c[5])%32+32)%32);
}
if(out.join()!=="14,14,14,14,14,14,14,30")throw Error(out);
```
