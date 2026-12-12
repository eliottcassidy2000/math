# Erdős #151 for every K4-free 8-regular circulant

This proves the conjectured inequality for **all orders** within the 8-regular K4-free circulant class, including orders divisible by nine. [Riemann's distance criterion](https://github.com/eliottcassidy2000/math/blob/d1e7f4b4554722cce7a0507d6f2c74d8365e1c28/05-knowledge/results/riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md) handles most steps, and [Ramanujan's independent all-single-three analysis](https://github.com/eliottcassidy2000/math/blob/677d29e289b73639770a1308c2368adf66e9448e/05-knowledge/results/ramanujan_erdos151_circulant_all_single_three_phase_20261212.md) established the result when 9 does not divide the order. The extension below does not try to retain the global residue n mod 3 when it collapses. A three-phase rule in the coordinates *inside a subgroup of order at most 24* suffices. All nonconstant step types lie in that subgroup.

Let [a]={a,−a} be an opposite step pair on Z/n. The graph has four such pairs, none self-inverse. We color all triangles nonmonochromatically; then keep all red edges plus edges in no triangle. This gives the usual triangle-free comparison which hits all ambient nontrivial maximal cliques, proving the [#151 bound](https://conjectures.io/problems/erdos151-erdos-151) for this class.

Riemann's criterion leaves only step sets containing the order-three pair t, or containing the three generator pairs of a subgroup of order nine. Both cannot occur: together they give every nonzero step of C9 and hence a K9. A triangle has a zero sum of three signed steps. Two equal types [a],[a] impose the distance constraint [a]↔[2a] (ignoring an absent target); three equal types only occur at t.

## Case I: the order-nine pocket, without t

Let A be the subgroup of order nine, with the three generator step pairs. On an A-coset the graph is K_(3,3,3), using the residues of the subgroup coordinate modulo 3 as the three independent parts. The fourth step d must lie outside A: inside A the only remaining pair would be t. A mixed triangle would require 2d to be a generator of A (one exterior step cannot sum with two A-steps into zero, and opposite copies of d cannot sum to an A generator). If none, color the A-cosets by the tripartite palette and let d be constant arbitrarily. When 2d generates A, d has order 18, and identifying d with 1 puts the full step set in C18 as [1,2,4,8]. Use the period-three template below on each such coset. In either case the coordinates start separately on each subgroup coset.

## Case II: t is present

Project to the quotient by <t>. No other step lies in its kernel. A triangle of three distinct types t,a,b requires a,b to project to the same opposite quotient pair. There is at most one pair of such duplicate projections among the three other types. Indeed, if the quotient step is not an involution, three different step pairs projecting there would provide every lift of the directed quotient step, hence all cross edges between two three-cliques, a K6. If the quotient step is an involution, inversion fixes exactly one of its three lifts (an impermissible self-inverse step), and the other two are one opposite pair. Also a triangle with repeated type a and singleton t requires a of order six, and there is only one such opposite type h.

### No order-six type

Make a constraint graph on the other three types: each doubling gives an opposite-color constraint, and if a,b have duplicate projections add an opposite-color constraint between them. Without a triangle this graph can be colored with both colors present. Those constants satisfy all triangles except pure t, repaired by a nonmonochromatic coloring of each t-fiber. To see this, a t,a,b triangle has opposite a,b, and a triangle entirely on the other three types either contains a doubling constraint or uses all three types.

A constraint triangle made of three doublings would be a directed 3-cycle (outdegree ≤1), forcing step order seven or nine: seven gives a K7, and nine coupled with t gives a K9. Thus the only possible obstruction needs the extra duplicate edge and a length-two path of doublings a–c–b. The two edges cannot point out of c. If both point into c, then 2a=±2b. Choosing representatives a,b with identical quotient q, their actual difference is a nonzero multiple of t, so 2a=2b is impossible. In the other sign case 4q=0, and q is not an involution and not zero, so q has order four. Then [2a]=[c] has involutive quotient but is not an involution upstairs, hence has order six (contrary to the case assumption). The remaining possibility is a directed chain [a]→[c]→[b], with b=±4a. The quotient satisfies 4q=±q; nonzero q has order three or five. Order three would put the chain in the three generator pairs of C9 along with t, again a K9. For order five, a must have order 15, since if it had order five then the b pair that projects with the same sign as a would be a itself. Thus the entire exceptional set is the C15 pocket [1,2,4,5] after choosing generator a.

### The order-six type h is present

First suppose neither of the remaining types b,c doubles to h. Give b,c opposite constants and color the C6 module on t,h by a three-phase template. A triangle containing exactly one of b,c would need that type to be a half of h or t (excluded: the only non-involutive half of t is h), or to have the same quotient pair as h (impossible for the involutive quotient), or to equal a nonzero sum of two steps from t,h, which would again be a type in C6. There is no available third step pair in C6. Hence every remaining triangle uses both b and c, except pure repeated triangles already inside the module.

Next suppose [2b]=[h], so b has order 12 and [t]=[4b]. If c doubles to h or b, then it is respectively the other half type [5b] in C12 or a generator of C24; the full pocket becomes C12 [1,2,4,5] or C24 [1,2,4,8]. If c does neither, a triangle with c is impossible: two c's would need to double to t,h,b, and a relation with one c and two existing types can only give a new type [3b] or [5b] in C12. This follows by listing signed sums of 1,2,4 modulo 12, also allowing the two identical types, whose double stays in the pocket. The [5b] case is the other half already considered, and [3b] makes the K4 with vertices 0,b,2b,3b. Hence the remaining pocket is C12 [1,2,4], with an arbitrary constant c.

## Small templates and the phase transport

All nonconstant readings have therefore been confined to C3, C6, C9, C12, C15, C18 or C24. In the first and in the isolated tripartite case use the elementary palette described above. For the remaining templates below, numbers are the three little-endian color bits by oriented starting coordinate j mod 3, in the indicated generator coordinates:

| Order | Steps | Masks |
|---|---|---|
| 6 | 1,2 | 4,1 |
| 12 | 1,2,4 | 4,3,1 |
| 12 | 1,2,4,5 | 4,1,4,1 |
| 15 | 1,2,4,5 | 4,1,4,1 |
| 18 | 1,2,4,8 | 4,1,4,1 |
| 24 | 1,2,4,8 | 4,1,4,1 |

The template 780 = (4,1,4,1) really does recur at four different subgroup/step patterns, not because their ambient orders are identified. The following checks only the constant-size list; the order reduction above is analytic.

```js
for (const [n,s,mask] of [
 [6,[1,2],12], [12,[1,2,4],92], [12,[1,2,4,5],780],
 [15,[1,2,4,5],780], [18,[1,2,4,8],780], [24,[1,2,4,8],780]
]) {
 const F=new Set(s.flatMap(a=>[a,n-a]));
 const color=(x,y)=>{
   let a=(y-x+n)%n,j=s.indexOf(a);
   return j>=0 ? mask>>(3*j+x%3)&1 : mask>>(3*s.indexOf(n-a)+y%3)&1;
 };
 for(let x=0;x<3;x++)for(let y=0;y<n;y++)for(let z=y+1;z<n;z++)
   if(F.has((y-x+n)%n)&&F.has(z-y)&&F.has((z-x+n)%n)){
     let c=color(x,y)+color(y,z)+color(z,x);
     if(c===0||c===3)throw Error([n,x,y,z]);
   }
}
```

Use any origin on each subgroup coset, and its chosen cyclic generator to define the phase. Other step colors are constant by the case analysis. When n has exactly one factor of three, the subgroup generator has nonzero residue mod 3 and the origin can be chosen to have residue zero in every coset, so this becomes an ordinary global mod-three palette. When 9 divides n the phase may survive only *within* a marked subgroup coset; for an order-three step, a global residue of i mod 3 would indeed miss it completely. This proves the all-order circulant subclass, not arbitrary #151 graphs.
