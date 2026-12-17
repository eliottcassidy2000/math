# Closing displacement compresses CRT clock cycles

This tightens the [path carry-packet method](https://github.com/eliottcassidy2000/math/blob/f02a1a13aebfd844709f88e5edf11949ab138518/research/gauss-crt-clock-cycle-sharp-bottleneck-and-proper-subforests.md). An m-cycle uses distinct odd primes p_i in (N,2N) as vertex moduli and denominator p_i p_j on each edge. All path windows are (0,1) in physical phase (Nx+2)/M with x=2z and speed 1+Nz. We seek an open unit window on the removed edge that no coherent speed can hit. Remove a bottleneck edge of denominator B. Put W=ceil(B/N), k=m-2, a=min p_i, Delta=max p_i-a and K=floor((W-1+3k Delta)/a).

If
    3 min(2W-1, (2K+1)(6k Delta+1)) < N,
there is a missed closing window. As before, all proper subfamilies lift, since edge projections are full and a forest is filled one vertex at a time. With the first m primes in zigzag order, any missed closing window attains the sharp bottleneck in that cycle model.

**Proof.** Let x_1 and x_(m-1) be the two end representatives along a realized path and let D=x_(m-1)-x_1. Consecutive representatives differ by d_j times the shared prime, with |d_j|<=3, since every representative is in [0,4N) and the shared prime is >N. Thus D=a S+E where S=sum d_j and |E|<=3k Delta. Also |D|<=W-1, so |S|<=K. The number of possible D is bounded by the minimum in the formula. For fixed D, the closing representative is x_1 plus the unique CRT shift that is zero at the first end prime and D at the last. Whatever internal choices produced D, their projections lie inside **one same** circular interval of at most W consecutive integers, since x_1 was in the first physical window. That interval meets at most three closing windows: before meeting four it would have to contain the entirety of two intervening windows plus two outer sites. Every closing window contains at least floor(B/N)-1 sites, and W>=N+2 in this model. This replaces an exponential carry-word count by a displacement count, linear in k Delta when the primes lie in a narrow enough band.

## Exact replay

The following successful sizes were found with all path windows fixed at zero. These are **sharp denominators for the listed lengths**, not upper bounds on allowed lengths or on existence with other path windows.

|N|Clock count|Sharp B|One missed closing window|Number missed|
|--:|--:|--:|--:|--:|
|64|13|9797|15|6|
|128|23|37241|16|2|
|256|43|150463|14|7|
|512|73|588143|31|15|

At N=128 and length 21 the all-zero path reaches every closing window, but lengths 22 and 23 both have omissions again. Thus failure of this restricted construction is not a monotone stopping rule.

For replay, use the first-prime zigzag path from the cited proof. Each column vector is a bitset of which first-end residues can reach the current residue. The following runs after path is formed by deleting a maximum-product edge; path's first and last vertices are incident to the deleted edge.

```js
function missed(N,path) {
  const first=path[0], last=path.at(-1), B=first*last;
  const win=(M,c)=>[Math.max(0,Math.floor((c*M-2)/N)+1),
                     Math.min(M-1,Math.floor(((c+1)*M-3)/N))];
  const bits=Array.from({length:first},(_,i)=>1n<<BigInt(i));
  let R=bits.slice();
  for(let i=0;i<path.length-1;i++) {
    const p=path[i],q=path[i+1],out=Array(q).fill(0n);
    const [a,b]=win(p*q,0);
    for(let x=a;x<=b;x++)out[x%q]|=R[x%p];
    R=out;
  }
  return Array.from({length:N},(_,c)=>c).filter(c=>{
    const [a,b]=win(B,c);
    for(let x=a;x<=b;x++)if(R[x%last]&bits[x%first])return false;
    return true;
  });
}
```

This is a physical clock-gluing obstruction, not a counterexample to Lonely Runner. The compressed mark is an endpoint displacement, not a claim that the internal carry history can be reconstructed.
