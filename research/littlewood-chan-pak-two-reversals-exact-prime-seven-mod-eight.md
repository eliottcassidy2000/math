# The entire 7-mod-8 prime lane for two backward tournament arcs

The [crossed and nested formulas](https://github.com/eliottcassidy2000/math/blob/7a5af608d5cf16657ebeb136dd3625fb074b6b31/research/littlewood-chan-pak-two-reversed-arcs-crossed-nested-exact-count.md) leave the case when the two reversals share a vertex. Closing it yields the exact prime spectrum in one residue class:

> A prime p≡7 mod 8 is a full Hamiltonian-path count of some tournament made from a transitive order by at most two arc reversals if and only if p is prime of the form 3·2^j−1 or 5·2^j−1 with j≥3.

In particular **31 cannot come from two reversals**, although [the asymmetric middle construction](https://github.com/eliottcassidy2000/math/blob/3e37afd7104f2c48052e97b1bc971afae4e8dd0b/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md) realizes it exactly. This is an all-order obstruction for a specific construction class, not an exclusion from the Chan–Pak spectrum.

## Shared-endpoint formulas

Let a<b<c be the three marked vertices and let x=b−a−1, y=c−b−1 be the intervening gap sizes. For two backward arcs with the same tail, c→a and c→b, the count is

    H_tail = 1_(y>0) + 2^(x+y+1) − 2^x + 2^y − 1_(x=0).

The same-head case is its reflection-reversal. Both jumps cannot occur in one path. With only c→a, take an arbitrary choice of the two increasing runs for the intervening vertices, except that the missing forward b→c kills the 2^x choices with b in the first run and every later interior vertex in the second. With only c→b there are 2^y choices; if x=0 the unused forward a→c is forbidden on precisely the placement with all y vertices in the second run. The entirely increasing path exists iff y>0.

For a backward chain c→b→a the count is

    H_chain = 1_(x>0 and y>0) + 2^x + 2^y + 2^(x+y).

Each individual jump gives the indicated binary placement count. Using both forces the consecutive triple c,b,a, with each other interior vertex choosing either increasing run. In particular for positive x,y the count factors as (1+2^x)(1+2^y); for a vanishing gap it is 1 plus a power of two. Neither produces a prime 7 mod 8.

## Finish the residue sieve

* With at most one reversal, or in disjoint reversal intervals, prime outputs are from an individual 1-plus-a-power-of-two factor (an adjacent reversal contributes 1). None is 7 mod 8.
* In the nested formula the only 7 mod 8 case is x+z=0 and y=1, giving 15.
* In the crossed formula the only 7 mod 8 cases, up to exchanging outer gaps, are (x,y,z)=(0,1,1) and (0,0,2), giving 23 and 15. To check this, if both outer gaps are positive, all terms beyond 1 are either 0 or 4 mod 8. If both are zero the count is 1 or 5. For x=0 and z≥1 the formula leaves only z=1 or 2 as candidates.
* For the shared tail, if y=0 nothing qualifies. If x=0 and y>0 the formula is 3·2^y−1, qualifying exactly for y≥3. If x,y>0, reduce to 1+2^y−2^x mod 8: the solutions are x=1,y≥3, giving 5·2^y−1, and x=2,y=1, giving 15.

This exhausts every pair of arcs. The crossed exception 23 already belongs to the first shared-tail family. Conversely those two families give all the stated prime candidates as actual tournament counts, on y+3 or y+4 vertices respectively. No unproved assertion about infinitely many primes in these families is needed.

## Shared-endpoint replay

```js
function hp(n,E){const N=1<<n,A=Array.from({length:n},(_,i)=>(N-1)^((1<<(i+1))-1));for(const [a,b] of E){A[a]^=1<<b;A[b]^=1<<a;}const d=new Uint32Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++){const c=d[s*n+i];if(c)for(let j=0;j<n;j++)if((A[i]&~s)>>j&1)d[(s|1<<j)*n+j]+=c;}let h=0;for(let i=0;i<n;i++)h+=d[(N-1)*n+i];return h;}
let checks=0;for(let x=0;x<=5;x++)for(let y=0;y<=5;y++){
 const a=0,b=x+1,c=b+y+1;
 let tail=(y>0?1:0)+2**(x+y+1)-2**x+2**y-(x===0?1:0);
 let chain=(x>0&&y>0?1:0)+2**x+2**y+2**(x+y);
 if(hp(c+1,[[a,c],[b,c]])!==tail||hp(c+1,[[a,b],[b,c]])!==chain)throw Error([x,y]);
 checks+=2;
}console.log(checks);
```
