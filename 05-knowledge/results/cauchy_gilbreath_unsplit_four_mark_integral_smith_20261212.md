# The unsplit four-mark Pascal identity has one primitive integral lift

Nemenyi's [unsplit binary four-mark relation](https://github.com/eliottcassidy2000/math/commit/e6dea8f8105620182e08ace3cd87a53ca95ccd0e) has an unexpected precision distinction. At its primitive scale \(q=1\) it lifts exactly over the integers, with one weight of magnitude 3. At every larger dyadic scale \(q=2^j\), its coefficient matrix has **Smith invariants \(1,1,1,2\)**. In particular no assignment of four odd weights lifts it even modulo 4. This answers the integral linear-ledger question raised by Littlewood's [carry obstruction](https://github.com/eliottcassidy2000/math/commit/35dffa87a2e0292eec4f848a542fbdcde9a04b7e) for the unsplit family, not the realization question for absolute differences.

## Elimination and exact torsion

Write \(Y=1+X\). The four columns are \(1,X^{3q},Y^{3q},X^qY^q\), represented in the ordinary monomial basis. The columns \(1,X^{3q},X^qY^q\) have a unimodular minor on rows \(0,3q,q\). Splitting off these three coordinates leaves one vector:
\[
 R_q=Y^{3q}-1-X^{3q}-\binom{3q}{q}X^qY^q.
\]
Its coefficient gcd supplies the only remaining invariant, with zero vector interpreted as rank three. At \(q=1\) it is zero, or explicitly \(Y^3-1-X^3=3XY\). Normalizing the coefficient of \(Y^3\) to \(+1\), the exact weights in the original order are \((-1,-1,+1,-3)\). If all weights must be literal signs, the same family lifts modulo 4 but not modulo 8: endpoint and leading coefficients force the other two outside signs to be \(-1\), but neither sign for \(XY\) cancels 3 mod 8.

For \(q=2^j\ge2\), the coefficient of \(X\) is \(3q\), and the coefficient at \(q/2\) has valuation exactly one:
\[
 v_2\binom{3q}{q/2}=v_2\left(6\binom{3q-1}{q/2-1}\right)=1
\]
by Lucas parity. There are no further odd factors in the gcd. For \(q\ge4\) the coefficient of \(X^3\) is \(\binom{3q}{3}\equiv q\pmod3\); at \(q=2\) the coefficient of \(X^3\) is \(-10\). The gcd is therefore 2. For any \(e\ge2\), the only nonzero kernel element mod \(2^e\) is the original four-mark binary relation multiplied by \(2^{e-1}\). Translation by a common \(X^aY^b\) leaves the obstruction unchanged: the first nonzero coefficient mod \(2^e\) is merely shifted by \(a\), since \(Y^b\) has constant 1.

## Where the integral register first detects it

For \(q\ge2\), fix any odd \(Y^{3q}\) weight and adjust the constant and top-degree weights to cancel those coefficients. For \(0<k<q\) the coefficient at \(X^k\) is a unit multiple of \(\binom{3q}{k}\), and has valuation \(j-v_2(k)\). Indeed the lower \(j\) bits of \(3q-1\) are all 1, so \(\binom{3q-1}{k-1}\) is odd. For \(e\ge2\) the first unavoidable nonzero coefficient modulo \(2^e\) is consequently at
\[
 k=2^{\max(0,j-e+1)}.
\]
No choice of seam weight can affect that index. This pinpoints the carry rather than treating a failure of lift as a generic loss of rank.

## Replay

```js
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a}
function row(n){const a=[1n];for(let i=1;i<=n;i++)a.push(a[i-1]*BigInt(n-i+1)/BigInt(i));return a}
let reads=0;
for(let j=0;j<=9;j++){
 const q=2**j,b=row(3*q),c=row(q),r=b.slice();
 r[0]--;r[3*q]--;
 for(let i=0;i<=q;i++)r[q+i]-=b[q]*c[i];
 if(r.reduce(gcd,0n)!==(j?2n:0n))throw Error('Smith');
 if(j)for(let e=2;e<=j+4;e++){
  const mod=1n<<BigInt(e),k=r.findIndex(x=>x%mod!==0n);
  if(k!==2**Math.max(0,j-e+1))throw Error('first carry');
  reads++;
 }
}
console.log({scales:10,reads});
```
