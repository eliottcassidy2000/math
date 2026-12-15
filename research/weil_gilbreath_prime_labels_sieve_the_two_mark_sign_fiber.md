# An independent primality sieve on the two-mark full-sign fiber

The [finite excess-gap classification](https://github.com/eliottcassidy2000/math/blob/2a7969d69b4dfe7e0ca196605ee1f1393cd1f7f2/research/heraclitus_gilbreath_actual_prime_full_sign_excess_gap_ray_20261215.md) of the actual comparison signs through 224743 leaves two labels \(x,y\) at prime addresses 5 and 11. Its simple arithmetic guard assumes \(y\equiv0\bmod11\) and \(y\) prime. Here the congruence is *not* supplied. Testing primality at a finite set of other labels does part of the work.

With 2 and 3 fixed, the checked fiber has \(x>4,\ y>4x-10\) and at the \(i\)-th zero-based prime address the label is
\[
 L_i(x,y)=3+(i-1)(x-3)+\big((p_i-3)/2-(i-1)\big)(y-3x+6).
\]
For prime-labelled tapes both \(x,y\) are odd, \(x\ge5\), and \(y-3x+6\ge2\). The excess coefficient in parentheses is nonnegative, since all original gaps after 3 are at least two. Thus \(L_i\ge p_i\). If \(x>5\), \(L_i>p_i\) for all \(p_i>3\). If \(x=5\) and \(y>11\), the inequality is strict for \(p_i\ge11\).

## Exact sieve results

For prime \(q\ge5\), a form \(L_i\equiv0\bmod q\) with \(p_i>q\) rules out that pair \((x\bmod q,y\bmod q)\), with no need to check whether the label might equal \(q\). Intersecting these exclusions gives:

| q | First endpoint leaving only the two residue pairs shown below |
|---:|---:|
| 5 | 89 |
| 7 | 173 |
| 11 | 337 |
| 13 | 373 |
| 17 | 937 |
| 19 | 971 |
| 23 | 1153 |
| 29 | 1613 |
| 31 | 1399 |

In each case the surviving pairs are \((5,11)\) and \((3,3)\) modulo \(q\). The second pair is genuine wheel-admissibility: it makes *all* \(L_i\equiv3\bmod q\), not zero. If \(x=5\), the \(q=11\) test through 337 excludes \((3,3)\), hence \(y\equiv0\bmod11\). Primality then gives \(y=11\), so the original tape is the only prime-labelled member through that cutoff.

If \(x>5\), the \((5,11)\) residue branch at any of these nine primes would make its own address \(L_{\pi(q)-1}\) divisible by \(q\), but strictly bigger than \(q\). Thus a nontrivial prime-labelled member through 1613 must instead satisfy
\[
 x,y\equiv3 \pmod{33\,426\,748\,355},\qquad
 x\ge 66\,853\,496\,713 .
\]
The lower bound uses odd \(x\): the modulus is odd, so the first positive allowable increment \(x-3\) is at least twice that product. This does **not** rule out the second branch or assert the full finite sign classification beyond its tested range. In particular it does not establish that primality alone closes the wall.

## Replay of the nine residue filters

```js
const qs=[5,7,11,13,17,19,23,29,31];
const ends=[89,173,337,373,937,971,1153,1613,1399];
const primes=[];
for(let n=2;n<=2000;n++) if(primes.every(p=>p*p>n||n%p)) primes.push(n);
for(let h=0;h<qs.length;h++){
 const q=qs[h];
 let S=Array.from({length:q*q},(_,j)=>[Math.floor(j/q),j%q]);
 for(let i=1;i<primes.length;i++){
  const p=primes[i]; if(p<=q)continue;
  const b=(p-3)/2-(i-1);
  S=S.filter(([x,y])=>(3+(i-1)*(x-3)+b*(y-3*x+6))%q!==0);
  if(S.length===2){
   if(p!==ends[h]||!S.some(([x,y])=>x===3&&y===3)||
       !S.some(([x,y])=>x===5%q&&y===11%q))throw Error(q);
   break;
  }
 }
 if(S.length!==2)throw Error(q);
}
if(qs.reduce((a,b)=>a*BigInt(b),1n)!==33426748355n)throw Error("wheel");
```
