# All mixed finite seeds distinguish Rule 218 from Rule 90

**Theorem.** A finite seed gives the same full rows in Rules 90 and 218 forever iff its support sits in one parity. This completes the mixed-seed separation of the [eight rules matching the Rule 90 impulse](https://github.com/eliottcassidy2000/math/blob/0958ed43dcb8373b8a8347f6c8fe849f9be16b94/research/hadamard-rule90-210-first-parity-contact.md). Rule 218 differs from Rule 90 only at the local triple 111.

## A marked pair admits an exact exit clock

In any Rule 90 row mark occupied neighbors i,i+1. Compare to the bi-infinite stationary Rule 90 word ...110110... whose 11 sits at i,i+1. It is stationary since its left and right neighbors XOR to the middle. The defect between the actual row and that stationary word follows Rule 90 by linearity and is zero at the two marked sites.

Let h be the smaller of the two outward distances from i−1 and i+2, respectively, to the first input defect. For finite rows these distances exist. At times t<h the four sites i−1,i,i+1,i+2 still read 0,1,1,0, since neither flank has any defect in its dependency interval. At t=h both middle sites still read 1, and at least one flank becomes 1. Its dependency interval contains exactly one defect, reached by the extreme path of coefficient 1: even if there is an equally near defect on the other side, that one lies outside this interval. Thus the first 111 **using the marked adjacent pair** appears after exactly h updates. Other pairs may see 111 sooner.

## Apply it at the first contact

A mixed input has an odd nearest opposite-rail gap 2d+1. By the first-contact theorem its Rule 90 row d has an occupied neighboring pair. The marked exit gives a finite 111, hence a difference at the following update. A nonempty one-parity input stays on a single parity and never has an adjacent pair.

For an input spanning n sites including both endpoints, the extreme occupied sites of row d are L−d and R+d. There is a stationary 1 among each two sites immediately outside either endpoint. Consequently h≤floor((n+2d)/2), and Rule 218 differs by time floor(n/2)+2d+1. This is a uniform bound, not asserted sharp. The direct census through width 21 finds the same worst first-triple time as the extremal two-pulse seeds; that narrower whole-width bound remains to prove. The two-pulse formula in the companion note gives first Rule 218 difference one or two rows **after** Rule 210, not zero or two.

For each of the other six nontrivial impulse-matching rules that flips 011 or 110, the first row with an adjacent pair already exposes both patterns at the endpoints of a finite one-run of length≥2. Therefore, among the eight rules matching Rule 90 on a singleton, only Rule 90 matches its entire orbit on *any given* mixed finite seed. The argument is not a result about the Rule 30 center or the actual-prime Gilbreath array.

## Replay

```js
function census(n){
let best=0, tested=0;
const T=(s)=>(s<<1n)^(s>>1n);
function bit(s,i){return i<0?0:Number((s>>BigInt(i))&1n)}
for(let w=1;w<(1<<n);w++){
 if(!(w&0x555555)||!(w&0xaaaaaa))continue;
 tested++;const shift=n+6;let s=BigInt(w)<<BigInt(shift);
 let d=0;while(!(s&(s>>1n))){s=T(s);d++}
 let ix=0,p=(s&(s>>1n));while(!(p&1n)){p>>=1n;ix++}
 const goal=(j)=>((j-ix+300)%3===2?0:1);
 let h=0;while(bit(s,ix-1-h)===goal(ix-1-h)&&bit(s,ix+2+h)===goal(ix+2+h))h++;
 let v=s,t=0, any;
 for(;t<=h;t++,v=T(v)){
  if((v&(v>>1n)&(v>>2n))&&any===undefined)any=t;
  const mark=bit(v,ix)&&bit(v,ix+1)&&(bit(v,ix-1)||bit(v,ix+2));
  if(Boolean(mark)!==(t===h))throw Error("marked seam");
 }
 if(any===undefined)throw Error("no triple");
 best=Math.max(best,d+any);
}
return {n,tested,best}
}
const r=census(14);
if(r.tested!==16129||r.best!==7)throw Error("count");
console.log(r);
```
