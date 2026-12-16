# An odd grade-r Newton payment requires exactly 2^r flips in the optimum

This strengthens the [eight-flip quartic obstruction](https://github.com/eliottcassidy2000/math/blob/edadc483d706d0987ecb55cf07499a259937b72c/research/gilbreath-eight-flip-quartic-resonance-parity.md) and explains the 16 flips in the [first odd two-slab quartic payment](https://github.com/eliottcassidy2000/math/blob/b4a8f6ec31e303655be79774512e1f27e9e6bcde/research/gilbreath-two-slab-first-odd-quartic-length-ten.md). The lower bound does not assume slabs, spacing, a preset quota except total mass, or a half-full center.

Let P(z)=Σ c_i z^i with c_i in {−1,0,1} be the signed change at distinct physical sites. Suppose the binomial moments below grade r vanish, so P(z)=(z−1)^r Q(z) over the integers. The grade-r payment is Q(1). If it is odd, Q(−1) is odd too, and
```
number of flips ≥ |P(−1)| = 2^r |Q(−1)| ≥ 2^r.
```
Equality forces every c_i (−1)^i on the support to have the same sign: one side is entirely even and the other entirely odd, with exactly 2^(r−1) entries each. Conversely, any such parity-separated equal-lower-moment pair with exactly that support automatically has odd payment. In particular no quartic change supported on 10, 12, or 14 sites pays an odd value, even without a layout constraint.

The support bound is sharp at every grade. Take P(z)=∏(z^{a_j}−1) with all a_j odd and each larger than the sum of the preceding ones. Distinct subset sums give 2^r physical sites; Q(1)=∏a_j is odd. Choosing successive smallest such odds gives lags 1,3,5,11,21,…, hence spans 20 at grade four and 41 at grade five. At minimum support **those spans are globally shortest**, not just shortest in this product family. The grade-four span-20 pair is unique up to reflection, sign reversal and translation; the grade-five census gives three pairs in [0,41] with the even party fixed as positive.

## Small-span replay

At minimum support, normalize the first site to 0 and search pairs of subsets of the even and odd sites. Moment matching below r is equivalent to ordinary power-sum matching through r−1. The parity criterion makes a separate odd-payment filter unnecessary, but the replay also computes and checks the payment.
```js
function scan(M,r){
 const a=[[],[]];
 for(let z=0;z<=M;z++)a[z&1].push(z);
 function make(p,fn){let v=[];function go(i,n,s,t,u,w){if(!n){fn(v.slice(),(r===4?[s,t,u]:[s,t,u,w]).join(),r===4?w:v.reduce((a,x)=>a+x*(x-1)*(x-2)*(x-3)*(x-4)/120,0));return;} for(let j=i;j+n<=a[p].length;j++){const x=a[p][j];v.push(x);go(j+1,n-1,s+x,t+x*x,u+x*x*x,w+x*(x-1)*(x-2)*(x-3)/24);v.pop();}}go(0,1<<(r-1),0,0,0,0);}
 const m=new Map(),rs=[];
 make(0,(t,k,w)=>{const h=m.get(k)??[];h.push({t,w});m.set(k,h);});
 make(1,(t,k,w)=>{for(const a of m.get(k)??[])rs.push({even:a.t,odd:t,word:w-a.w});});
 return rs;
}
for(const [r,L,n] of [[4,20,1],[5,41,3]]){
 const hit=scan(L,r);
 if(scan(L-1,r).length||hit.length!==n||hit.some(x=>!(x.word&1)))throw Error("census");
 console.log(r,hit);
}
```

The geometric move required by a particular reserve or live selection can still cost more, because the available orientations of the sites may be restricted. This result is about designed switches, not prime realization.
