# One projective sign behind the golden pentagons and the eight-state Paley carrier

This is a concrete identification of the two frames, in the classical language of [Paley two-graphs and skew two-graphs](https://ericmoorhouse.org/pub/twogr.pdf). It connects the [five-label quintic packets](https://github.com/eliottcassidy2000/math/commit/a28be70892c977f8eff719eefa7a591f6435bfd3) with the [eight-state exterior carrier](horned_exterior_minimal_tournament_state_orbit_20261213.md), not to a proof of universal Chan–Pak coverage.

For distinct points a,b,c of the projective line over an odd finite field, choose nonzero columns v_a,v_b,v_c. Put
```
S(a,b,c)=χ(det(v_a,v_b) det(v_b,v_c) det(v_c,v_a)),
```
where χ is the quadratic character. Changing any column scale changes its product by a square. Applying a single projective linear map of determinant d multiplies every sign by χ(d). Swapping two points multiplies S by χ(−1). Hence the same formula gives an unordered two-color relation in square character −1, and an orientation of triples when −1 is nonsquare.

There is also an exact four-point compatibility: for an ordered quadruple (a,b,c,d),
```
S(a,b,c) S(a,b,d) S(a,c,d) S(b,c,d) = 1.
```
Each determinant occurs twice up to four net sign reversals. Consequently one marked link determines all triple signs: for distinct x,y,z different from the mark a, multiply its three pair readings S(a,x,y), S(a,x,z), S(a,y,z). This is an explicit rule for restoring the unmarked relations, not a relabeling count.

With v_∞=(1,0), v_x=(x,1), the link at infinity is just χ(y−x). Two familiar carriers are obtained without changing the formula:

* **q=5, six addresses.** The two finite links are complementary undirected pentagons (jumps ±1 and ±2). The full projective group acts on the six addresses, and its stabilizer at ∞ is exactly the affine group of order 20 of the [golden quintic](../05-knowledge/results/golden_quintic_recursive_colors_20261203/PACKET.md). Nonsquare affine slope swaps the pentagons; translations keep each one. The address count is six, even though the link has five labels.
* **q=7, eight addresses.** The finite link is the Paley tournament (outgoing jumps 1,2,4). The preserving stabilizer at ∞ is the affine square-slope group of order 21, so the degree-eight action recovers the old carrier (the point actions have the same Borel stabilizer under GL(3,2)≅PSL₂(7)). A nonsquare determinant reverses the sign of every triple, not one exceptional arc. Thus every new choice of mark carries another seven-label Paley reading, while the entire eight-point object carries the projective transport.

The full preserving groups are indeed PSL₂(5) and PSL₂(7). An element fixing ∞ must preserve its link. A pentagon has automorphism group of order 10. For the Paley tournament, fixing 0 restricts its three out-neighbors to rotations of a directed triangle. Fixing all three also fixes the three remaining nonzero labels because their incidence patterns against the out-neighbors are distinct. Thus the Paley link group has order at most 21, attained by the affine square-slope subgroup. The two bounds for the full preserving groups are therefore 6·10 and 8·21, already realized by PSL. Multiplying by any nonsquare-determinant map supplies the entire global reversing coset.

## The true third-moment boundary

For every odd finite field of order q, PGL₂(q) acts sharply transitively on ordered triples of distinct projective points: send the triple to ∞,0,1. Its index-two PSL subgroup acts transitively on pairs, because the pointwise stabilizer of two points contains a nonsquare dilation. It has exactly two free orbits of ordered triples, read directly by S. If F counts fixed points of a uniform group element, the falling factorial moments of orders one, two, three are therefore (1,1,1) for PGL and (1,1,2) for PSL by Burnside. All moments of order at least three are (q+1)_k divided by the group order, because only the identity fixes three distinct points. In an arithmetic realization with those Frobenius distributions, the same distinction is the prime-average test from the quintic packet calculation. The standard frame calculation itself makes no assertion of a new Galois realization.

At q=5 and 7, the accompanying exact permutation replay also verifies that preserving the global triple signs is equivalent to even permutation within the sign-preserving-or-reversing group. The projective exterior carrier and the actual 7p construction remain distinct: the factor 21 in the Paley point stabilizer cannot be ignored when counting ordered Hamilton paths.

## Replay

```js
function verify(q) {
 const n=q+1,V=Array.from({length:n},(_,i)=>i),
 sq=new Set(Array.from({length:q-1},(_,i)=>(i+1)*(i+1)%q));
 const mod=x=>(x%q+q)%q;
 function det(i,j) {return i===q?1:j===q?q-1:mod(i-j);}
 function sig(x,y,z) {return sq.has(mod(det(x,y)*det(y,z)*det(z,x)))?1:-1;}
 const triples=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)triples.push([i,j,k,sig(i,j,k)]);
 const out={preserve:0,reverse:0,moments:[0,0,0],plusMoments:[0,0,0],evenTest:0};
 function visit(p) {
   if(p.length<n){for(const x of V)if(!p.includes(x))visit(p.concat(x));return;}
   const [i,j,k,s]=triples[0],f=s*sig(p[i],p[j],p[k]);
   if(triples.some(([i,j,k,s])=>s*sig(p[i],p[j],p[k])!==f))return;
   let parity=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(p[i]>p[j])parity=-parity;
   if(parity!==f)throw "sign/parity";out.evenTest++;
   const m=p.filter((x,i)=>x===i).length, a=[m,m*(m-1),m*(m-1)*(m-2)];
   if(f===1){out.preserve++;a.forEach((v,i)=>out.plusMoments[i]+=v);}
   else out.reverse++;
   a.forEach((v,i)=>out.moments[i]+=v);
 }
 visit([]);
 const link=V.filter(x=>x<q).map(x=>V.filter(y=>y<q&&y!==x&&sig(q,x,y)===1));
 return {q,...out,link};
}
for(const q of [5,7])console.log(verify(q));
```
