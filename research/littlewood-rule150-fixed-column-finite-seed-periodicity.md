# Rule 150 fixed columns: exact periodicity test for every finite seed

A fixed column of Rule 150 started from a finite binary seed is eventually periodic **if and only if the seed is reflection-symmetric about that column**. In the symmetric case the column is constant from time zero, equal to the seed's central bit. This differs from [the Rule 90 finite-seed result](https://github.com/eliottcassidy2000/abstract-structures/blob/ec2b34bf010fa7ea5036200ddc856a3bbcc52389/abstract-concepts/rule90-fixed-column-stern-terminal-shell.md#every-finite-seed-a-classification-of-eventually-periodic-columns) precisely on that one central bit: Rule 90 goes dark at every positive time. The result concerns additive public dynamics, not the Rule 30 center.

For a nonsymmetric seed let J be the farthest distance from the observer at which exactly one of the two reflected sites is occupied. For every power of two B>J, put r=B−J. Then every q≡1 mod 4 gives the exact difference

    column(Bq+r) XOR column(r) = 1.

In particular every proposed period p has a contradiction on arbitrarily late pairs of times whose separation is a multiple of p: take B divisible by the 2-part of p and choose an odd multiple q of the odd part of p with q≡1 mod 4.

## Proof

Translate the observer to zero. Write P_t(X)=(X^−1+1+X)^t over F₂ and f_j(t)=[X^j]P_t. Reflection gives f_−j=f_j, so the observed column is Σ_(j=0)^J a_j f_j(t), where a_0 is the central seed bit and a_j for j>0 is the XOR of the two corresponding seed sites. The center coefficient f_0(t) is always one: Frobenius gives f_0(2t)=f_0(t) and f_0(2t+1)=f_0(t), since the shifted terms have odd exponent. This proves the easy case.

For the other case use P_(Bq+r)=P_q(X^B)P_r(X). Because P_r has support in [−r,r], at every j between 0 and J only the zero coarse translate contributes, except at j=J. There the translate at +B touches exactly the leftmost fine coefficient at j−B=−r, which is 1; the translate at −B does not enter, and more distant translates are outside. Thus f_j(Bq+r)=f_j(r)+1_(j=J) f_1(q). Finally f_1(2t)=0 and f_1(2t+1)=f_0(t)+f_1(t); therefore f_1(q)=1 at q≡1 mod 4. The folded coefficient a_J is one, proving the claimed difference. This uses an exact single contact with the farthest unmatched seed site, not just a population comparison.

## Direct replay

```js
function bit(x,j){return j<0?0:Number(x>>BigInt(j)&1n);}
function next(g){return g^(g<<1n)^(g<<2n);}
const row=[1n];for(let t=1;t<=1024;t++)row.push(next(row.at(-1)));
let checks=0;
for(let J=1;J<=8;J++)for(let mask=1<<J;mask<1<<(J+1);mask++){
 function F(t){
  let v=0;
  for(let j=0;j<=J;j++)if(mask>>j&1)v^=bit(row[t],t+j);
  return v;
 }
 for(let K=0;K<=5;K++)if(2**K>J){
  const B=2**K, r=B-J;
  for(let o=1;o<=9;o+=2){
    const q=o%4===1?o:3*o;
    if(F(r)===F(B*q+r))throw Error([mask,K,o]);
    checks++;
  }
 }
}
console.log(checks);
```
