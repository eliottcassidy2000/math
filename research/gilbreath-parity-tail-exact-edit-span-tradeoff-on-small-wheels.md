# Finite edit–span tradeoff for the parity-only prime tail

**Exact for residue wheels**, hence necessary for actual consecutive primes above the wheel primes. The [near-minimum edit-rate theorem](https://github.com/eliottcassidy2000/math/blob/1eab782e9fc9835528e75065e268116a6c86bfb4/research/gilbreath-parity-tail-edit-minimal-wheel-span-tax.md) gives an asymptotic wheel slope at half edits. Here we retain the exact finite edit count, complementing the [primorial threshold with unrestricted upward edits](https://github.com/eliottcassidy2000/math/blob/94ebe003f2e4bb66d31c7d7f1fcb20782eae7717/research/gilbreath-parity-tail-primorial-fence-with-height-edits.md) and the [span-only wheel](https://github.com/eliottcassidy2000/math/blob/0a3e9e7eec8a1b904c4251fed874588008826d4e/research/gilbreath-parity-tail-exact-wheel-span-and-odd-run-recursion.md).

## Exact modulo 3 price

Let a>0 be the reference half-gap, not divisible by 3. An edit raises a and preserves parity. An edit pattern has a lift modulo 3 iff no two unedited sites are adjacent. Indeed, in the two nonzero prime residues the unedited step has one orientation. Other step types are stationary (half-gap 0 mod 3) or the reverse (half-gap −a mod 3). There must be exactly one reverse in each edited run between unedited sites, and at most one in either boundary edited run. For a≡1 mod 3 the cheapest stationary/reverse edits cost +2/+4 above a, so use reverses only in interior edited runs. For a≡2 mod 3 the costs are +4/+2, so use one reverse in every nonempty edited run. Initial and final residues are free, and the steps then attain the lower bound. In particular, optimizing placement for exactly e edits in L gaps is feasible iff e≥floor(L/2). The least excess half-span above aL is

    a≡1 mod 3:  2e+2 max(0,L−e−1)
    a≡2 mod 3:  4e−2 min(e,L−e+1).

The second line uses the largest possible number min(e,L−e+1) of nonempty edited runs, while filling the mandatory internal runs. The price is not inferred from independent step densities: the orientation must be restored after each unedited step.

## Exact finite three-prime wheel

For a=1 or 2, use half-offset sites that are units modulo W=105 by the same translation as in the span-only wheel result. For allowed residues x,y the cheapest possible step b is the first integer ≥a congruent to y−x mod W and to a mod 2. If b>a it has the one-edit label. If b=a it has the no-edit label, while the cheapest step to the same residue with the one-edit label is b+2W. Replacing a step by its cheapest representative with the same label preserves the endpoints modulo W. Thus shortest-path recursion with state (step count, edit count, residue) certifies the optimum and does not need greedy monotonicity.

For 64 gaps these are **full prime-value spans**, twice the half-span:

| Exact edits | odd (a=1) | even (a=2) |
|--:|--:|--:|
| 32 | 812 | 856 |
| 33 | 692 | 844 |
| 36 | 476 | 712 |
| 39 | 428 | 628 |
| 43 | 428 | 544 |
| 64 | 628 | 788 |

The global odd minimum is 428, attained for exactly 39 through 54 edits. The global even minimum is 544, uniquely at 43 edits. One additional edit at the minimum feasible budget saves 120 full units in the odd case but only 12 in the even case.

```js
function wp(a,L,W){
 const R=Array.from({length:W},(_,i)=>i).filter(i=>i%3&&i%5&&i%7);
 const adj=R.map(x=>R.map((y,j)=>{
   let b=a;while((x+b-y)%W)b+=2;
   return [j,b,b===a?0:1,b===a?b+2*W:b];
 }));
 const f=Array.from({length:L+1},(_,e)=>R.map(()=>e===0?0:1e9));
 let X=f;
 for(let t=0;t<L;t++){
  let Y=Array.from({length:L+1},()=>R.map(()=>1e9));
  for(let e=0;e<=t;e++)for(let i=0;i<R.length;i++)if(X[e][i]<1e9)for(const [j,b,z,bb] of adj[i]){
   Y[e+z][j]=Math.min(Y[e+z][j],X[e][i]+b);
   if(!z)Y[e+1][j]=Math.min(Y[e+1][j],X[e][i]+bb);
  }
  X=Y;
 }
 return X.map(x=>Math.min(...x));
}
const [odd,even]=[1,2].map(a=>wp(a,64,105));
for(const [i,x,y] of [[32,812,856],[33,692,844],[36,476,712],[39,428,628],[43,428,544],[64,628,788]])
 if(2*odd[i]!==x||2*even[i]!==y)throw Error('replay');
if(odd.flatMap((x,i)=>x===Math.min(...odd)?[i]:[]).join(',')!==Array.from({length:16},(_,i)=>i+39).join(',')||
 even.flatMap((x,i)=>x===Math.min(...even)?[i]:[]).join(',')!=='43')throw Error('min locations');
```

The finite bound prices lifts before testing larger wheels or the signed folded heights. No wheel walk is claimed to occur among consecutive primes.
