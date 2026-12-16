# Affine half-gap adjustment lowers the 14-switch prime-admissibility price

The [pure-dilation obstruction](https://github.com/eliottcassidy2000/math/blob/369f65d8b1a38b7370814ea5eb5a63308e5758ad/research/weil-gilbreath-hidden-swaps-prime-residue-dilation.md) for the depth-61 hidden-switch cube does not extend to an affine adjustment. Replace every half-gap a by L a+C, L>0 odd and C≥0 even, the same for all 16,384 words. The exact least largest **ordinary gap** for which all words share a locally permissible starting residue is **17,122,770**, attained at L=59,325 and C=8,383,410. In the pure-dilation subclass, the corresponding largest ordinary gap is 6·307,444,891,294,245,705. This is an exact local admissibility comparison, not a primality result.

The adjustment preserves all the hidden records of the switch experiment: first-layer minima of a are sent to L min+C, first differences are multiplied by L, and every later folded row is likewise multiplied by L. Starting parity is unchanged and apex parity is unchanged. Initial masses and ordered endpoints remain common to all words. Thus the half-gap records are still indistinguishable in the same sense even after changing the baseline.

## Exact residue reduction

Let t be the prefix index and x the undilated prefix address. Use the union of addresses from the earlier proof. The pairs (t,x) are (i,i), i=0,1,2; then
```
(4j+3,7j+3), (4j+4,7j+5 or 7j+6),
(4j+5,7j+8), (4j+6,7j+9)      for 0≤j<14,
```
and the four terminal pairs (56+t,98+t), t=3,…,6. After affine adjustment the normalized prefix address is Lx+Ct. Its value after multiplication by 4 is B t+L(4x−7t), with B=7L+4C the half-gap block stride. For an odd prime p not dividing B, coverage therefore depends only on L/B mod p. Checking the 77 union addresses shows that no nonzero-stride ratio avoids coverage at p=3,5,7,11,13,17,19, so their product 4,849,845 divides B. For p dividing B, the residual labels 4x−7t are
```
0,−3,−6,−9,−12,−15,−18,−8,−4.
```
They cover p=3,5,7 when p does not divide L, forcing 105|L. They cannot cover p≥11. No prime greater than the address count can be covered, and the common start can be chosen odd at 2. CRT now gives exactly the desired local admissibility criterion.

The objective largest half-gap is 3L+C=(B+5L)/4. B is an odd multiple of the forced product; for each such B, test odd multiples of 105 satisfying B−7L≥0 and B−7L≡0 mod 8. Their first admissible value is best at fixed B. When B+525 exceeds four times the best known half-gap, no larger stride can improve. This is the complete finite replay below. The minimizer's stride is 33,948,915.

The common starting residue does not say the different words occur at the same start. The conditional Dickson-plus-omissions argument in the pure-dilation paper applies to each fixed admissible affine word separately, and does not anchor any at prime 2.

~~~js
const M=14,A=[];
for(let t=0;t<3;t++)A.push([t,t]);
for(let j=0;j<M;j++)for(const [t,x] of [[3,3],[4,5],[4,6],[5,8],[6,9]])
 A.push([4*j+t,7*j+x]);
for(let t=3;t<=6;t++)A.push([4*M+t,7*M+t]);
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;};
const mod=(a,p)=>(a%p+p)%p;
let Q=1,mods=[];
for(let p=3;p<=A.length;p+=2)if(prime(p)){
 const good=[];
 for(let l=0;l<p;l++)
  if(new Set(A.map(([t,x])=>mod(t+l*(4*x-7*t),p))).size<p)good.push(l);
 if(!good.length)Q*=p;
 mods.push([p,good]);
}
if(Q!==4849845)throw Error("forced stride");
let best=null;
for(let k=1;;k+=2){
 const B=k*Q;
 if(best&&B+525>4*best[0])break;
 const test=mods.filter(([p,g])=>B%p&&g.length<p)
  .map(([p,g])=>[p,new Set(g.map(x=>mod(x*B,p)))]);
 let L0=105;
 while((B-7*L0)%8)L0+=210;
 for(let L=L0;7*L<=B;L+=840){
  const C=(B-7*L)/4,H=3*L+C;
  if(best&&H>=best[0])break;
  if(test.every(([p,s])=>s.has(L%p))){best=[H,L,C,B];break;}
 }
}
if(String(best)!=="8561385,59325,8383410,33948915")throw Error(best);
for(const [p] of mods)
 if(new Set(A.map(([t,x])=>mod(best[1]*x+best[2]*t,p))).size===p)throw Error(p);
~~~
