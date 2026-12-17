# Row costs and parity costs choose different first primes at width 84

On the [exact minimum 12-prime banks for the two depth-66 subtrees](https://github.com/eliottcassidy2000/math/blob/c1705281826c40fcac877da2a4020b7332a8a309/research/collatz-width84-two-prefixes-sharp-12-prime-final-bank-selective-ternary.md), the final audit's optimum order starts with **19** if a test is charged once per live suffix, but with **577** if a test is charged once per live parity of a suffix. Both first choices are forced at the joint optima, even after considering all thirteen minimum inventories. We use [the exact parity collapse](https://github.com/eliottcassidy2000/math/blob/529f9d561dad7e1981fde9489a79ecfe794e3784/research/collatz-width84-eight-old-labels-collapse-to-one-parity-bit.md).

| Configuration (same minimum-inventory constraint) | Total row-prime tests | Total parity-prime tests |
| --- | ---: | ---: |
| Best inventory and order for the metric | 5,244 (19 first) | 9,191 (577 first) |
| Require the fewest strong tables (three) and the fewest rows consulting them (eleven) | 5,404 | 9,191 (577 first) |

The optimal counts in the first row are unchanged if each inventory enables only its minimum set of strong tables (use three ternary digits at those primes, zero at all others). The two columns optimize separately. Counting rows is the model for a vectorized two-parity test; counting live parities prices one scalar test per still-possible phase. This is an ordered audit over the existing 2,335 coarse survivors. Larger inventories, bit acquisition cost, and DFS visits are not optimized here.

## Exact recurrence by subset sums

For each suffix row, store the set of bank primes that veto its left parity and the set that veto its right parity. After queried subset U, a parity is live iff its veto set is contained in the complement of U. Build separate histograms for each of those two masks and for their union. Their subset sums give numbers of live left parities, right parities, and rows where **both** parities still live. Sum the first two to price parity tests; subtract the third to price a single test per live row. Given state U the next test charges that value regardless of which prime is chosen next. Minimize the charged amount plus the optimal child value over remaining primes. No unexpanded choice of phase is used.

## Replay

Read M and primes from the [generator and minimum-inventory proof](https://github.com/eliottcassidy2000/math/blob/c1705281826c40fcac877da2a4020b7332a8a309/research/collatz-width84-two-prefixes-sharp-12-prime-final-bank-selective-ternary.md); it also computes all thirteen inventories and the minimum strong-table sets for each. Their mask convention gives the odd class 51 (bits 0,1,4,5) and the even class 204; every mask is one of 0,51,204,255. The two representative bits in the following code are therefore exact, not samplings.

```js

function ord(bank,tern,parity,M,P){
 const b=bank.map(p=>P.indexOf(p)),n=b.length,N=1<<n,l=new Int32Array(N),r=new Int32Array(N),j=new Int32Array(N),bits=b.map((_,i)=>1<<i);
 for(const row of M){let x=0,y=0;for(let i=0;i<n;i++){const m=row.u[b[i]][+tern.includes(bank[i])];if(!(m&1))x|=bits[i];if(!(m&4))y|=bits[i];}
  l[x]++;r[y]++;j[x|y]++;
 }
 for(const h of bits)for(let i=0;i<N;i++)if(i&h){l[i]+=l[i^h];r[i]+=r[i^h];j[i]+=j[i^h];}
 const F=new Int32Array(N),C=new Int32Array(N);
 for(let u=N-2;u>=0;u--){
  const z=(N-1)^u, cost=l[z]+r[z]-(parity?0:j[z]);let m=Infinity;
  for(let i=0;i<n;i++)if(z&bits[i]){const v=F[u|bits[i]];if(v<m){m=v;C[u]=bits[i];}else if(v===m)C[u]|=bits[i];}
  F[u]=cost+m;
 }
 const path=[];for(let u=0;u<N-1;){const h=C[u]&-C[u];path.push(bank[Math.log2(h)]);u|=h;}
 return [F[0],path,bank.filter((p,i)=>C[0]>>i&1)];
}

```
