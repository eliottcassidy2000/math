# Four near-even cube scans can be far from any zero-scan tape

[Four exact zero scans](https://github.com/eliottcassidy2000/math/blob/ef9c1fb8c9ef975a1b1ea5e01f8b24bc9c155ab9/research/hardy-gilbreath-sliding-cube-scan-sharp-periodicity.md) characterize an even 8-periodic delayed difference. There is **no uniform Hamming stability** from the fraction of failed faces: a family has total normalized failure O(1/P), but requires exactly P/2 physical half-gap parity flips to join that kernel.

Let P=2^m with m≥4, and take the delayed difference t_i=0 for 0≤i<P/2 and t_i=1 for P/2≤i≤P+2. This is a possible delayed difference x_i XOR x_(i+P) because the constraints are disjoint paths. Scan the four length-P windows starting at 0,1,2,3. The unshifted scan is exactly even: its tape is just the top address bit, and a three-dimensional face has either 0,4 or 8 ones. A shifted scan differs from this Boolean function at just a boundary slab of one, two or three positions. Each position is in binom(m,3) faces per scan, out of (P/8)binom(m,3). Summing the four costs bounds the average failing fraction by 12/P. Specifically the counts are

    0, C(m,3), 2 C(m−1,3), 3 C(m,3)−4 C(m−1,2)+2(m−2).

For the third count, the two changed points differ in one digit. For the fourth, the three changed points are three corners of a square: two pairs differ in one digit, one pair differs in two, and a face contains all three exactly if it uses those two axes. Inclusion-exclusion for XOR gives the stated count.

An 8-periodic candidate has equally many disagreements in the first P positions regardless of its period: each residue sees P/16 zeros and P/16 ones, so the count is P/2. An even period with its first three bits one attains that bound, as it can also match the final three ones. Moreover, the only delayed-difference edges that share a physical bit are the three pairs at i and i+P for i=0,1,2. The original t bits on these two edges are opposite, while any 8-periodic candidate assigns them the same bit. Exactly one mismatch per such pair must be repaired, so a physical flip cannot fix two mismatches. Conversely each needed edge flip is realized at a free endpoint. The minimum number of raw flips therefore equals the P/2 delayed-difference cost.

At P=8192, 1,342 of 1,171,456 named face tests fail across all four windows (about 0.115%), yet the exact repair cost is 4,096 raw flips. This is a deterministic obstruction to inferring proximity from the unweighted face fraction; it does not construct a prime gap tape. A more stable test bank would need to distinguish large-scale phase seams, not just exact zero syndromes.

```js
function count(m,L=4){
 const P=1<<m,D=P/2;
 const bit=(i)=>Number(i>=D);
 let num=[];
 for(let a=0;a<L;a++){
   let z=0;
   for(let p=0;p<m;p++)for(let q=p+1;q<m;q++)for(let r=q+1;r<m;r++){
      const T=(1<<p)|(1<<q)|(1<<r);
      for(let v=0;v<P;v++)if(!(v&T)){
          let x=0;
          for(let u=T;;u=(u-1)&T){x^=bit(a+v+u);if(!u)break;}
          z+=x;
      }
   }
   num.push(z);
 }
 const C=(m,k)=>k===1?m:k===2?m*(m-1)/2:m*(m-1)*(m-2)/6;
 const chk=[0,C(m,3),2*C(m-1,3),3*C(m,3)-4*C(m-1,2)+2*C(m-2,1)];
 if(num.join()!==chk.join())throw Error([m,num,chk]);
 let best=P+L;
 for(let w=0;w<256;w++){
   let z=0;for(let b=w;b;b&=b-1)z^=1;
   if(z)continue;
   for(let i=0;i<P+L-1;i++)z+=bit(i)^(w>>(i&7)&1);
   best=Math.min(best,z);
 }
 if(best!==P/2)throw Error([m,best]);
 return {P,num,best};
}
console.log([4,5,6,7,8,9,10,11,12,13].map(m=>count(m)));
```
