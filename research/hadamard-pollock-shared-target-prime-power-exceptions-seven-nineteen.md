# Exceptional shared-index Pollock fibers at 7 and 19, to every depth

For both targets from the same five indices with the quartet norm zero modulo the modulus, fix the index sum \(h=O-4T\). The [joint target chart](https://github.com/eliottcassidy2000/abstract-structures/blob/011696a6e7c43062dbfad014c68a0b0074445767/concepts/pollock-local-vs-global/shared-fifth-index-joint-target-fibers.md) reduces the fiber to the image of \(P_h(a)=a(19a^2-8ha+h^2)\). The remaining exceptional prime-power sizes are as follows. Write \(v=\min(v_p(h),k)\) for modulus \(p^k\).

## At 7: a ramified linear branch replaces the singular cube class

For \(j=v_7(a)<v\) and \(3j<k\), the outputs have valuation \(3j\), with \(2\cdot7^{k-3j-1}\) values. After dividing out \(7^{3j}\) the unit input gives the two nonzero cubic leading residues, each lifting regularly. Sum over these \(j\). The remaining branch contributes 1 if \(3v\ge k\). Otherwise put \(u=k-3v\); it contributes
\[
2\cdot7^{u-1}+7^{\max(0,u-2)}.
\]
Indeed, after scaling \(h,a\) by \(7^v\) the remaining \(h\) is a unit. Translate the input to depress the cubic; its linear coefficient is \(-7h^2/57\). The unit inputs give two ordinary classes, while substitution of \(7t\) for the translated input gives 49 times a polynomial that is linear with unit coefficient mod 7. Thus the critical branch is a whole cylinder at depth two, not a succession of cube fibers.

## At 19: changing the valuation of h changes the local degree

If \(v=0\), the reduction is a genuine quadratic. Its nine regular output classes lift freely. Its single critical branch lifts to a 19-adic critical point and is equivalent to a unit times a square on \(19\mathbb Z_{19}\): the quadratic coefficient there is a unit, and the remaining cubic factor is absorbed by a square root congruent to 1. The count is
\[
9\cdot19^{k-1}+1+9\!\!\sum_{1\le i,\ 2i<k}19^{k-2i-1}.
\]

If \(v\ge1\), then \(j=v_{19}(a)<v-1\) gives valuation \(1+3j\); when this is below \(k\), it contributes \(6\cdot19^{k-3j-2}\) values by regular unit cube lifting. All remaining inputs can be written \(a=19^{v-1}b,\ h=19^v H\). Then
\[
P_h(a)=19^{3v-2} b(b^2-8Hb+19H^2).
\]
Put \(u=k-3v+2\). The remaining branch contributes 1 if \(u\le0\), and \(13\cdot19^{u-1}\) otherwise. In the second case \(H\) is a unit, so the depressed cubic mod 19 has nonzero linear coefficient and every one of its 13 image classes has a regular lift. All low strata have valuations strictly below \(3v-2\). This completes the exceptional prime-power image counts for the shared-index chart, not a global representation claim.

Scaling \(h,a\) simultaneously by a unit scales \(P_h(a)\) by its cube. Thus the replay needs only one representative \(h=p^v\) at each valuation. The full joint count is obtained by weighting each nonterminal \(v\) by \((p-1)p^{k-v-1}\) and the terminal stratum by one.

```js
function count(p,k,v){
 if(k<=0)return 1;
 let sum=0, g=3;
 const stop=p===19&&v>0?v-1:v;
 for(let j=0;j<stop;j++){
  const w=3*j+(p===19?1:0);
  if(w<k)sum+=(p-1)/g*p**(k-w-1);
 }
 if(p===7){
  if(3*v>=k)return sum+1;
  const u=k-3*v;
  return sum+2*7**(u-1)+7**Math.max(0,u-2);
 }
 if(v>0){
  const u=k-(3*v-2);
  return sum+(u>0?13*19**(u-1):1);
 }
 return 9*19**(k-1)+1+Array.from({length:Math.floor((k-1)/2)},(_,i)=>9*19**(k-2*(i+1)-1)).reduce((a,b)=>a+b,0);
}
for(const [p,K] of [[7,6],[19,4]])for(let k=1;k<=K;k++){
 const q=p**k;let total=0;
 for(let v=0;v<=k;v++){
  const h=BigInt(p)**BigInt(v),Q=BigInt(q),seen=new Set;
  for(let z=0;z<q;z++){const a=BigInt(z);seen.add((a*(19n*a*a-8n*h*a+h*h)%Q+Q)%Q);}
  const c=count(p,k,v);
  if(seen.size!==c)throw Error([p,k,v,c,seen.size]);
  total+=c*(v===k?1:(p-1)*p**(k-v-1));
 }
 if(k===1&&total!==(p===7?21:181))throw Error('prime count');
}
```
