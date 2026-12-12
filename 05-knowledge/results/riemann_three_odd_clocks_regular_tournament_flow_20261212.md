# Regular tournaments can distinguish clocks with the same invariant tournament count

The unweighted invariant counts in [Euclid's odd-clock reconstruction](./euclid_odd_smith_clocks_invariant_tournament_reconstruction_20261212.md) retain one bit per unordered-pair orbit. Here regularity means every vertex has outdegree (n−1)/2. This adds a flow constraint on those bits. The standard odd-order pair-orbit counting background appears in [Tournaments and even graphs are equinumerous](https://link.springer.com/article/10.1007/s10801-022-01197-0).

## The marked cycle-flow dictionary

Let one fixed permutation have m labeled odd cycles of sizes a_i. Let g_ij=gcd(a_i,a_j), l_ij=lcm(a_i,a_j). Write B=A−Aᵀ for the signed tournament matrix. Regularity is exactly B1=0. Inside each cycle, invariance forces a cyclic orientation, whose contribution to any signed row sum is zero, and there are 2^((a_i−1)/2) choices.

Between cycles i,j, the diagonal shift has g_ij orbits, each of length l_ij. A sign on one such orbit contributes signed aggregate flow +l_ij or −l_ij. Thus the complete signed flow on that pair is l_ij s_ij with s_ij in {-g_ij,-g_ij+2,…,g_ij}, and exactly binom(g_ij,(g_ij+s_ij)/2) assignments realize it. Regularity is equivalent to Kirchhoff's equation at every cycle: the sum of outgoing signed flows is zero. Indeed rows on the same cycle have equal signed sum, and the flow is their sum over the cycle. Therefore the exact number is 2^((n−m)/2) times the constant Laurent coefficient of

    product over i<j of ((x_i/x_j)^l_ij + (x_j/x_i)^l_ij)^g_ij.

This is a weighted finite flow problem, not just a gcd orbit count. The condition involves labeled cycles; quotienting by identical lengths would count different objects.

## Three cycles: a complete test

Let a≤b≤c be odd and L=lcm(a,b,c). Regular invariant tournaments exist iff **L≤ab**. A flow on a quotient triangle must be a circulation of one common signed magnitude. That magnitude must be an odd multiple tL of L: every l_ij is odd, every s_ij is odd, and each L/l_ij is odd. Conversely every odd nonzero t with |t|≤ab/L works, because the three pair capacities are ab,ac,bc. Each admissible t contributes

    2^((a+b+c−3)/2) × product over pairs ij of binom(g_ij,(g_ij+tL/l_ij)/2).

Signs are taken with a cyclic orientation on the quotient triangle. The two signs of t have the same binomial weight. When a,b,c are powers of the same odd prime p, say p^α≤p^β≤p^γ, existence has the exact condition α+β≥γ. For an odd number of cycles, L≤min_{i<j}(a_i a_j) remains sufficient: choose a regular orientation of the quotient complete graph and send magnitude L along every edge. Necessity was shown only for three cycles.

**Worked separator at 23 sites.** The clocks (3,5,15) and (7,7,9) both have gcd sum 9 and hence fix 2^(10+9)=524,288 labeled tournaments. The first fixes exactly 2^10·2·1·3·10=61,440 regular ones; the second fixes none because 63>49. This is the first possible separator by existence among clocks with exactly three odd cycles, even allowing length one, by the finite sweep below. At 27 sites the only regular-compatible three-cycle types are (1,13,13), (5,11,11), and (9,9,9). The first is excluded if the Moore cycles must be genuine, rather than admitting fixed sites.

## Changing the carrier can remove the obstruction

There is an explicit equivariant regular lift, but it changes n to 2n+1. From any signed tournament matrix B, take two ordered copies of the vertices and one extra fixed vertex. In that order the signed matrix is

    ( B       I−B      −1 )
    ( −I−B   B         1 )
    ( 1ᵀ      −1ᵀ       0 )

where the last columns are vectors of ones with the indicated signs. The matrix is skew with off-diagonal entries ±1, and its rows sum to zero. The doubled permutation and the new fixed vertex preserve it exactly iff the original permutation preserves B, as seen from the first diagonal block. Every invariant tour thus injects into invariant regular tours after this lift, not necessarily on the original clock. The exact 23-site obstruction and the padded construction should not be conflated.

## Short replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a*b/gcd(a,b);
let first=null, at27=[];
for(let n=3;n<=27;n+=2){
  const seen=new Map();
  for(let a=1;3*a<=n;a+=2)for(let b=a;a+2*b<=n;b+=2){
    let c=n-a-b;
    let s=gcd(a,b)+gcd(a,c)+gcd(b,c),ok=lcm(lcm(a,b),c)<=a*b;
    if(seen.has(s)&&seen.get(s).ok!==ok&&!first)
      first=[n,seen.get(s).triple,[a,b,c]];
    seen.set(s,{ok,triple:[a,b,c]});
    if(n===27&&ok)at27.push([a,b,c]);
  }
}
if(JSON.stringify(first)!=="[23,[3,5,15],[7,7,9]]")throw Error(first);
if(JSON.stringify(at27)!=="[[1,13,13],[5,11,11],[9,9,9]]")throw Error(at27);
```

Archive routes: Frobenius antipodal regularity (the row-balance constraint), the C₃ cyclic phase carrier (one conserved triangle circulation), and #151 weighted seam repairs (capacity and number of witnesses are separate). No statement here gives a joint regular minimax tournament for several permutations on the same sites.
