# Five deletions, five clean appends, zero fifth height coefficient

The [fourth-order example](https://github.com/eliottcassidy2000/abstract-structures/blob/f778e02e8fc55a20e569fbb713ffd3243752e89d/concepts/marked-path-jet-comparison/gilbreath-pure-fourth-order-omissions-zero-top-coefficient.md) and [four-clean-append triple](https://github.com/eliottcassidy2000/math/blob/2ee8bac60bd7ff8acaeacd7b881ec7e54a22450c/research/cauchy-gilbreath-three-omissions-four-clean-intervening-appends.md) can be combined at order five. Start with the genuine odd-prime prefix through 59, and omit 61, 67, 71, 79, 89. The entire fifth-order omission is necessary: all 31 proper subsets have binary bottoms through 137. The full omission gives the (prime, bottom) trace

    (73,1) (83,0) (97,0) (101,0) (103,0) (107,0) (109,0)
    (113,2) (127,2) (131,1) (137,1).

In particular, five retained primes *after* the last omission are clean, with bottom zero. At 113 the integer multilinear coefficient of the product of all five omission bits is exactly zero. The failure indicator at that same endpoint is the product of all five bits. A smaller witness starts at 11, omits 13,17,37,41,43, and fails at 47; all proper subsets stay binary through 73, and the fifth height coefficient also vanishes.

Comparison with the [transposed Pascal parity formula](https://github.com/eliottcassidy2000/math/blob/477f258eafd85c4ea0170b9d96a792a446da41e2/research/cauchy-gilbreath-omission-parity-transposed-pascal-theorem.md): let b be the 0/1 integer representative of the parity table and h the height table. The exact identity at 113 is h = b + 2 x1 x2 x3 x4 x5. Thus the integer top coefficient of b is −2, although its mod-2 top coefficient is zero. The information to retain is the threshold correction itself, not the high-order coefficient of h or the mod-2 coefficient of b. These are synthetic omissions from otherwise genuine prime data, not consecutive-prime counterexamples.

## Independent literal integer replay

```js
function run(start,omit,mark,end){
  let h=[],full=[];
  for(let m=0;m<32;m++){
    let e=[],last=0,trace=[];
    for(let p=3;p<=end;p+=2){
      let prime=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){prime=false;break;}
      if(!prime||omit.some((o,j)=>p===o&&(m>>j&1)))continue;
      if(last){let x=(p-last)/2,a=[x];for(const y of e){x=Math.abs(x-y);a.push(x);}e=a;
        if(p>start)trace.push([p,x]);if(p===mark)h[m]=x;}
      last=p;
    }
    if(m<31&&trace.some(([,x])=>x>1))throw Error("improper failure");
    if(m===31)full=trace;
  }
  const c=h.slice();
  for(let j=0;j<5;j++)for(let m=0;m<32;m++)if(m>>j&1)c[m]-=c[m^(1<<j)];
  if(c[31]!==0||full.find(([,x])=>x>1).join()!==mark+",2")throw Error("witness");
  return {h,full};
}
const a=run(59,[61,67,71,79,89],113,137);
if(a.full.filter(([p])=>p>89&&p<113).join()!=="97,0,101,0,103,0,107,0,109,0")throw Error("delay");
run(11,[13,17,37,41,43],47,73);
```
