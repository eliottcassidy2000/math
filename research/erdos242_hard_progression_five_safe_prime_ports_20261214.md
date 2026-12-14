# Five fixed first denominators cover 77% of the p≡1 mod 840 progression

For primes p≡1 mod 840, take a safe-prime port q=2r+1 and the chosen first denominator N=(p+q)/4. The forced divisor gcd((q+1)/4,210) supplies named factors. Extending [the exact mod-23 row](https://github.com/eliottcassidy2000/math/commit/62b35081e18eff412c97e48c5a7acefedf9cd466), the ports q=11,23,47,59,83 certify a fixed row on collectively **77.0058748%** of the primes in this progression, asymptotically. This is a lower bound from those five specific denominator forms and residue classes alone; it is not a best-known global estimate or a solution of [Erdős #242](https://www.erdosproblems.com/242). More inputs outside the certified classes can have successful rows, including these same ports.

## Factor-copy automaton

The fixed row reduces to the target set `{-1,-p,-p^(-1)}` in the quotient of divisor residues D/D; see the linked mod-23 proof for reconstruction of the two denominators. Use a primitive root g, and start with Q={0} in log coordinates. Each active factor copy of log a changes Q to Q+{0,a,−a}. Carry P=log_g(4)+sum of the factor logs, which is log_g(p) since p=4N mod q. Record a failed multiset when it is mixed (contains a nonsquare) and Q misses r and r+P, since Q is symmetric. If r is already reached, every continuation succeeds. If Q consists of the whole even subgroup H, every continued all-square branch stays there, and the first nonsquare addition forces r; no mixed failure lies along that branch. These prunings only remove branches known to have no mixed failure. The remaining states strictly enlarge Q at each step: if an active shift stabilized Q, it would have order 2 or r (or generate the whole group), forcing r in Q, Q=H, or the full group. Thus all multisets are checked finitely. Use a sorted additional list and seed the forced factors first so each active multiset is examined once.

The forced factors in these hard-class ports are squares for a structural reason: for each odd ℓ dividing the forced divisor, q≡−1 mod ℓ and q≡3 mod 4, so reciprocity gives (ℓ/q)=1. If 2 is forced then q≡7 mod 8 and (2/q)=1. Therefore **any nonsquare residue of p implies a mixed box**, since p≡4N. Every nonsquare residue missing from the failed-mixed list unconditionally works, even without using the factorization of the particular N.

| Port q | Forced factors | Mixed failures | Largest failing k | Guaranteed residues p mod q |
|---|---|---:|---:|---|
| 11 | 3 | 3 | 3 | 7,8,10 |
| 23 | 2,3 | 3 | 4 | 7,10,11,15,17,19,20,21,22 |
| 47 | 2,3 | 930 | 14 | 11,15,22,23,31,35,39,41,43,44,45,46 |
| 59 | 3,5 | 4185 | 16 | 18,23,39,44,47,54,55,56,58 |
| 83 | 3,7 | 126352 | 24 | 47,53,55,62,71,76,79,80,82 |

The five tests use pairwise coprime prime moduli also coprime to 840. CRT and the prime number theorem in fixed progressions give the relative coverage
`1−(7/10)(13/22)(34/46)(49/58)(73/82)=18531741/24065360`.
This is the density of the certified residue union, not the exact density of primes admitting a decomposition using one of these ports.

## Replay (JavaScript)

```js
function scan(q, seed, g) {
  const n=q-1, r=n/2, F=(1n<<BigInt(n))-1n, v=[1];
  for(let i=1;i<n;i++)v.push(v[i-1]*g%q);
  if(new Set(v).size!==n)throw Error("not primitive");
  const L=new Map(v.map((x,i)=>[x,i]));
  const R=(x,k)=>((x<<BigInt(k))|(x>>BigInt(n-k)))&F;
  const T=(x,a)=>x|R(x,a)|R(x,n-a);
  const H=v.reduce((D,x,i)=>i%2?D:D|(1n<<BigInt(i)),0n);
  const A=seed.map(x=>L.get(x)), missedP=new Set();
  if(A.some(a=>a%2))throw Error("not square seed");
  let failed=0, max=0;
  function go(D,l,P,mix){
    if(D===H||(D&(1n<<BigInt(r))))return;
    if(mix&&!(D&(1n<<BigInt((P+r)%n)))){
      failed++;max=Math.max(max,A.length);missedP.add(v[P]);
    }
    for(let a=l;a<n;a++){
      A.push(a);go(T(D,a),a,(P+a)%n,mix||(a&1));A.pop();
    }
  }
  go(A.reduce(T,1n),1,(L.get(4)+A.reduce((a,b)=>a+b,0))%n,0);
  return [failed,max,v.filter((_,i)=>i%2).filter(x=>!missedP.has(x)).sort((a,b)=>a-b)];
}
for(const a of [[11,[3],2],[23,[2,3],5],[47,[2,3],5],[59,[3,5],2],[83,[3,7],2]])
  console.log(a[0],JSON.stringify(scan(...a)));
```

The remaining roughly 23% are not counterexamples. The method does not prove that any of these same fixed ports, or any alternative, succeeds for each such prime.
