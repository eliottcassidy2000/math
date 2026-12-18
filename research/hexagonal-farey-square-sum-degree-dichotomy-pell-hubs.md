# Hexagonal Farey square-sums: finite square hubs, infinite nonsquare hubs

Use [the quartic test](https://github.com/eliottcassidy2000/math/blob/dbb4448e679c66160c557e70c3455cbb6e18b4a3/research/cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md), and keep its distinction between a labelled ray and an unordered norm pair. The graph here is on norm labels A: it joins A and B when some determinant-one Eisenstein basis has those norms and A+B=k². This is the norm graph, not the Farey graph with all rays retained.

**The complete degree dichotomy among nonisolated labels:** a square label has finite degree, with an exact divisor formula. A nonsquare label has infinite degree. Every nontrivial component is infinite and bipartite. In particular a 3→5 odd-cycle transition cannot come from this overlap alone, unlike in the unrestricted square-sum graph.

## One marked norm, two kinds of certificate

Fix A. Write S for the off-diagonal entry in the doubled Gram matrix. By the pinned norm criterion, an adjacent label is exactly a positive B=k²−A where k is positive even and

    S² − A(2k)² = −(4A²+3).

Indeed 4AB−S²=3 and the integral hexagonal basis is reconstructed by the reduction in the original proof. Two signs of S give the same norm pair.

If A=s², let d and D be the positive factors 2sk−|S| and 2sk+|S|. Their product is 4s⁴+3 and they are odd. Reversing these operations gives precisely the formula

    dD=4s⁴+3, d≤D, d+D≡0 (mod 8s),
    k=(d+D)/(4s), B=k²−s²>0.

So distinct valid divisor pairs give distinct neighbors. The first nonisolated square label is 1, of degree one. The next is **169**, of degree **two**, with neighbors **13,287** and **98,427**. All integer squares between 1 and 169 are handled by the divisor formula, whether or not they are primitive norms.

For nonsquare A and one solution, put Y=2k. Choose a positive norm-one unit in Z[√A] congruent to 1 modulo 4. Such a unit exists: take an integer Pell unit and a positive power whose reduction in the finite unit group of (Z/4Z)[√A] is 1. Starting with S>0 and Y>0, multiplication by that unit preserves the norm, S odd and 4|Y. The coefficients increase without bound, giving distinct positive B and genuine determinant-one norm pairs. This is an all-size conclusion, not a numerical scan.

The construction can also retain the **same chosen ray**, not just the norm. Orient a witness basis (u,v) of determinant +1 and squared norm Q(u)=A; choose the actual signed doubled cross term S. In the Pell step choose the unit congruent to 1 modulo lcm(4,2A), so the new S stays S modulo 2A. If the old S is negative, start with that signed value: the element S+Y√A is still positive since its norm is negative and Y>0; high positive powers give both coefficients positive. Now v′=v+((S′−S)/(2A))u is integral and keeps determinant +1. Its doubled cross term is S′; the Gram determinant fixes Q(v′)=(S′²+3)/(4A). Thus there is no hidden switch to a different representative of the norm A. This works for each fixed primitive ray with an overlap neighbor.

## Graph implications

For a primitive Eisenstein ray, the norm is odd: the quadratic form x²+xy+y² is 1 mod 2 on the three nonzero binary vectors. Because k is even, each edge joins a label 1 mod 4 to a label 3 mod 4; no edge joins two square labels. For a fixed A, the square neighbors B=s² also give (k−s)(k+s)=A, so there are only finitely many of them regardless of whether A is square. Every nonsquare nonisolated vertex therefore has infinitely many **nonsquare** larger neighbors. In each nontrivial component one can choose an embedded full ternary tree with strictly increasing norm along its edges, by choosing three fresh nonsquare neighbors at each stage. This is subgraph containment, not a claim that every component is an induced tree. Because the unit orbit preserves the fixed ray, the same greedy construction chooses an actual determinant-one ternary tree of rays whose norms are globally distinct. The Pell branch does not by itself identify any signed Collatz dynamics.

## Exact divisor replay

```js
function sqHub(s){
 const A=s*s,L=4*A*A+3,ans=[];
 for(let d=1;d*d<=L;d++)if(L%d===0){
   const D=L/d;
   if((d+D)%(8*s))continue;
   const k=(d+D)/(4*s),B=k*k-A;
   if(B>0)ans.push([B,k,d,D]);
 }
 return ans.sort((a,b)=>a[0]-b[0]);
}
const H=Array.from({length:13},(_,i)=>[i+1,sqHub(i+1)]).filter(x=>x[1].length);
if(JSON.stringify(H)!=="[[1,[[3,2,1,7]]],[13,[[13287,116,19,6013],[98427,314,7,16321]]]]")
 throw Error(JSON.stringify(H));
```
