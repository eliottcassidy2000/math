# Two signed seams give four different square-chord cutoffs

For the fixed Pell family retaining the two genuine length-32 Collatz joins, condition on a signed 47 table seam and a signed 727 table seam (the windows need not be the same). In the initial repeated 110 ascent, the earliest permitted shifted square-chord rungs are bounded as follows.

| Rail at 47 | Rail at 727 | First gap passing this sieve | Earliest ending time allowed | Necessary rung |
|---|---|---:|---:|---:|
| plus | plus | 3745 | 3750 | 1250 |
| plus | minus | 2305 | 2310 | 770 |
| minus | plus | 1933 | 1938 | 646 |
| minus | minus | 8719 | 8724 | 2908 |

No table seam or surviving local candidate asserts a chord, a third fresh join, an aliquot edge, or descent. These are exclusion bounds conditional on the indicated pair of signed seam marks. They do not require the seam windows to align.

## Proof of the two signs

Use the [47 seam formulas](https://github.com/eliottcassidy2000/abstract-structures/blob/fe4537fd68d2a7b6a1e39a8082b84fafca08cf4f/concepts/guarded-computation/collatz-least-fixed-pair-signed-47-seams-and-covering-rungs.md) and [Weil's 727 comparison](https://github.com/eliottcassidy2000/math/blob/189046ed1236ad3a5d9e34a9e58e574dfc0f5200/research/collatz-fixed-pair-next-signed-727-seam.md): Z_i=9B(9/8)^i/64 hits s·39/64 at 47 and s·171 at 727. The scale 9/64 is a square and 9/8 is a square at each prime, since both primes are 7 modulo 8. The plus targets are nonsquares (check 39 at 47 and 171 at 727); multiplying by −1 reverses the class at both. Therefore a plus mark forces B into the nonsquare class, and a minus mark into the square class, whichever window carries it.

[Riemann's shifted-chord sieve](https://github.com/eliottcassidy2000/math/blob/1023bc060d8f2efdc953a3e007fad5f2cd584a3c/research/collatz-winning-pair-no-shifted-square-chord-through-rung-645.md) reduces a possible square to B·C a square, where C=(2^D+3^(o(r+D)−o(r)))·2^((D+1) mod 2), D is the gap, o(t)=2 floor(t/3)+(t mod 3), and the starting phase r is 0 or 2. The starting time is at least 3 or 5 respectively. A nonzero C must have the same quadratic character as B at each of the two seam primes. If C vanishes there we conservatively retain the candidate. Apply these two signs jointly, not as a test at the product modulus with only one Jacobi symbol.

Extend the prior small-prime sieve through gap 8724 (any earlier ending time must have a gap smaller than this). It leaves ten gap/phase pairs. Three are removed by the odd-order test. For the gap 1645 the known factor is 113329. At gap 4993 it is 19531 and at gap 8611 it is 103393, each with exponent one. A square B·C would require B=0 mod p. The formula PB=8·3²⁰v²+K therefore fixes v² mod p. At 19531 this would itself be a nonsquare. At 103393 the forced v² instead makes u²=6v²−5 a nonsquare, so the *other* register of the same Pell clock is needed. This is separate from merely factoring the gap expression.

Of the seven surviving pairs, the two Legendre signs leave the first candidate in each sector as shown in the table. Convert ending time to a rung by 3k≥u. The signs are tied to the signed table comparisons, not to the sign of a Collatz orbit value or a third square join.

## Replay

Keep the original proof's prime bank and its `sieve` function from the linked code (drop the old final test beginning `const z=sieve`). Append this independent extension. All new prime, valuation and squareclass tests are checked directly.
```js
const limit=8724, before=sieve(limit,bank).out;
const o=t=>2*Math.floor(t/3)+t%3;
const C=(d,r)=>(2n**BigInt(d)+3n**BigInt(o(d+r)-o(r)))*2n**BigInt((d+1)%2);
const leg=(x,p)=>{const y=pm(Number(mod(x,BigInt(p))),(p-1)/2,p);return y===p-1?-1:y;};
const X=[[1645,2,113329,'v'],[4993,2,19531,'v'],[8611,2,103393,'u']];
for(const [d,r,p,which] of X){
 for(let q=2;q*q<=p;q++)if(p%q===0)throw Error('prime');
 const q=BigInt(p),x=mod(-K*BigInt(pm(Number(8n*J%q),p-2,p)),q),c=C(d,r);
 if(c%q||c%(q*q)===0n||leg(which==='v'?x:6n*x-5n,p)!==-1)throw Error('veto');
}
const six=before.filter(([d,r])=>!X.some(x=>x[0]===d&&x[1]===r));
const rows=six.map(([d,r])=>[d,r,leg(C(d,r),47),leg(C(d,r),727)]);
const out=[];
for(const a of [1,-1])for(const b of [1,-1]){
 const e=rows.filter(x=>(x[2]===0||x[2]===-a)&&(x[3]===0||x[3]===-b))
  .map(([d,r])=>[d+(r===0?3:5),d,r]).sort((x,y)=>x[0]-y[0])[0];
 if(!e)throw Error('no candidate in finite window');
 out.push([a,b,e[1],e[2],e[0],Math.ceil(e[0]/3)]);
}
if(JSON.stringify(out)!=='[[1,1,3745,2,3750,1250],[1,-1,2305,2,2310,770],[-1,1,1933,2,1938,646],[-1,-1,8719,2,8724,2908]]')throw Error(JSON.stringify(out));
console.log({before,rows,out});
```
