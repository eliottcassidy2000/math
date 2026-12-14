# A finite prime-label rank witness excludes all later cheap terminal paths

**PROVED deterministic criterion + VERIFIED exact prime rank.** A fixed rectangle of early prime mod-4 labels can rule out cheap paths for every later endpoint, not merely for the endpoints in a computation. On the actual prime tape, for every endpoint index n≥1,048,703 and all r,H≥0 with r+H≤101, every path from the left-wall cell to one of the r+1 newest gaps has integer sibling cost greater than H. In particular a starting half-gap in that band with height at most H+1 cannot contribute a wall height above 1.

This makes [Gauss's piecewise-periodic terminal obstruction](https://github.com/eliottcassidy2000/math/blob/4e047362f90036806e000a3fa88504d27cde4519/research/gilbreath_fixed_terminal_band_all_path_budgets_diverge_20261214.md) finitely testable in one direction. It is different from [a finite scan of terminal origins](https://github.com/eliottcassidy2000/abstract-structures/blob/f7e8af95dc59b5c9ed90ac453ff5d7a422146377/abstract-concepts/gilbreath-right-band-integer-toll-certificate.md): the rectangle here uses only early prime labels, not height data or trailing primes. The two marked matrix axes of the [abstract staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) retain which bits belong to the row and column coordinates.

## The rank obstruction

Index odd primes from p₀=3 and write b_i=(p_i−1)/2 mod 2. For the endpoint n, define c as the binary lower Pascal transform of (b_n,b_(n−1),...,b₀). Let S be the shift and Δ=1+S. Fix a dyadic P≥r+1 and a dyadic rectangle width B≥P. If there is a candidate path with at most H odd skipped siblings and at most r right-end deletions, then **every** aligned rectangle (b_(Bx+y)) with 0≤x<A, 0≤y<B, and AB−1≤n−P, has F₂-rank at most

    10(r+H)+12.

Indeed at interval [l,v] a left deletion skips sibling parity (Δ^e c)_k, with e=n−v and k=v−l. This is Pascal's adjacent-row identity as in Gauss's proof. The index k decreases exactly once at every step. Mark all right deletions and all odd left skips as bad, at most r+H positions. Between bad positions, e is fixed with 1≤e≤r+1, and Δ^e c is zero. Therefore c is P-periodic **within** each such good interval, by Δ^P=1+S^P. Apart from c₀ and c_n, this partitions c into at most r+H+1 good intervals and at most r+H singletons.

A singleton at address h, after Pascal inversion, contributes 1[h is a submask of n−i] to b_i. On i=Bx+y the block containing n−i depends on x and a one-bit borrow test on y; its low bits depend only on y. Lucas separates the test into a product of a row function and a column function for each of the two borrow cases. Hence its rectangle rank is at most 2.

For a P-periodic function f truncated at index T=Pq+t, write k=Pu+b, 0≤b<P, for an inverse read (k=n−i). By Lucas and Pascal telescoping, the read is
```
  A(b) binom(u−1,q) + C(b) binom(u−1,q−1)  (mod 2),
```
where A(b) is the XOR of f(a) for a≤t submask of b, and C(b) is the same for a>t. Indeed the upper high-index cutoffs for these two groups are q and q−1 respectively; an empty sum is zero. Here u≥1 because k≥P. The high address u−1 is exactly floor(((n−P)−i)/P). Since P divides B, splitting ((n−P)−i) at width B again involves only the two borrow cases. Within one case each binomial bit (by Lucas) separates into row and column factors; A(b) and C(b) depend only on y. The whole periodic prefix thus has rank at most 4. A periodic interval is the XOR of two such prefixes, of rank at most 8. Summing the interval and singleton ranks gives 8(r+H+1)+2(r+H+2), as claimed. This proof uses the actual endpoint n in the factorization but the resulting rank ceiling is uniform in n.

The integer charge is at least the count of odd skipped siblings. Hence a rectangle of rank above the ceiling rules out all later paths with the stated integer budget too. There is no uniform conclusion here for budgets large compared to that rank, or for all shifting middle origins.

## Prime witnesses and replay

The initial 1024×1024 rectangle of mod-4 prime labels has rank 1023. For r+H≤101 the rank ceiling is 1022, and one can always take P=128 or smaller. Thus n≥1024²−1+128=1,048,703 is sufficient. The 256×256 rectangle gives rank 255, so r+H≤24 already works for n≥65,567 (P≤32).

```js
function ranks(){
 const lim=16500000, s=new Uint8Array((lim>>1)+1), p=[];
 for(let q=3;q*q<=lim;q+=2)if(!s[q>>1])
   for(let j=q*q;j<=lim;j+=2*q)s[j>>1]=1;
 for(let j=3;j<=lim&&p.length<1048576;j+=2)if(!s[j>>1])p.push(j);
 if(p.length!==1048576||p.at(-1)!==16290073)throw Error("prime inventory");
 for(const [B,want] of [[64,64],[128,127],[256,255],[512,511],[1024,1023]]){
   let rank=0;
   const piv=Array(B).fill(0n), bit=piv.map((_,j)=>1n<<BigInt(j));
   for(let x=0;x<B;x++){
     let row=0n;
     for(let y=0;y<B;y++)if((p[B*x+y]>>1)&1)row|=bit[y];
     for(let y=B-1;y>=0&&row;y--)if(row&bit[y]){
       if(!piv[y]){piv[y]=row;rank++;break;}
       row^=piv[y];
     }
   }
   if(rank!==want)throw Error("rank "+B+": "+rank);
 }
}
ranks();
```

These are unconditional permanent certificates from finite data, not an empirical assertion that the budget is exceeded at each of a long list of endpoints. They do not prove a growing asymptotic rate for prime rank or an unrestricted Gilbreath wall bound. [Weil's twin-prime barrier for a parity-only certificate](https://github.com/eliottcassidy2000/math/blob/028b76f47f0a7de9a046d45a4e9aba3e73274303/research/weil_gilbreath_parity_only_wall_certificate_would_imply_twin_primes_20261214.md) is a reason to use this partial exclusion with integer tolls elsewhere.

## Sharper accounting: share the cutoffs at adjacent pieces

Let t=r+H. There is in fact the stronger rank ceiling **6t+8**. Extend the at most t+1 periodic good pieces into the bad positions, using their existing P-periodic phase, making a piecewise periodic word on the whole address range [0,n]. Assign each gap between good pieces to one of the adjoining pieces. Before the first and after the last use their respective periodic extensions. If there are no good positions, use the zero word instead. This adds no new piece. Correct any errors on the at most t+2 exceptional addresses by singleton columns, at rank cost ≤2(t+2). In the piecewise periodic word write each interval as two periodic prefixes. At each common breakpoint the ending and starting masks combine by XOR into **one** periodic prefix rather than two. A word with g pieces thus needs at most g periodic prefixes (g−1 shared breakpoints and the final cutoff at n), at rank cost ≤4(t+1). The same prime rank data now exclude **r+H≤169** at every n≥1,048,831 (allow P≤256), and **r+H≤41** at n≥65,599 (P≤64). The original inequalities remain valid at their earlier deadlines.
