# Every period multiple for the separate-start four-gram sensor

For period dividing 15k and exactly the two exceptions 12 and 16, the number C(k) is **2^(8k)** if 7 does not divide k, and **2^(11k−1)** otherwise. Both counts distinguish the two output polarities. In particular C(7)=2^76. The counts for *least* eventual period 15k follow by Möbius inversion on the divisors of k, using the [divisibility obstruction for separate starts](https://github.com/eliottcassidy2000/math/blob/2a39d9ac2209185acf5efe9e1b11888e7c52df93/research/gilbreath-gap-nine-one-universal-bit-two-exceptions.md).

The [core graph and period-15 chart](https://github.com/eliottcassidy2000/math/blob/a6d3bc0df3b8347d6d0cce6221ac26e9c9b516b9/research/gilbreath-gap-nine-all-optimal-eventual-period-fifteen-bits.md) refine as follows for the noncore operand x. Every admitted class modulo 105 fills all of its fibers modulo 11 and 13:

```
x mod 15   neighbor    allowed x mod 7
0          8           0,3,5
1          16          0,2,3,5,6
3          2           0,1,2,4,5
4          10          1,2,5
7          4           1,2,4,6
9          8           2,3,5,6
12         8           2,3,5,6
```

The chart checks every free-operand template at 3,5,7,11,13. The checked eventual affine differences give distinct failures before the last gap for all sufficiently large operands. A separate last gap, when free, is chosen by CRT; if it is the same as the operand, the replay uses that one value. There are only 14 offset sites on each tape, so primes beyond 13 are automatic with separate starts. CRT lets each witness pump through every higher digit compatible with the chart. Thus the upper residue screen also supplies all necessary tail-color constraints.

If 7 does not divide k, the seven rows force 7k bits out of 15k. The three fixed-core edges are 4–10, 6–8 and 6–12. The first is already built into residue class 4, the second takes one free bit, and the third holds because 12 must be patched. The patch at 16 contributes one free bit via its attached class. Net exponent 8k.

If 7 divides k, the 28 classes mod 105 force 4k bits, leaving 11k. Now literal 4 lies outside its forced row (4 mod 7), so the 4–10 edge costs an additional bit. Literal 12 and 16 still lie in the specified forced fibers, and the other core contributions are unchanged. Net exponent 11k−1.

This uses separate admissibility, not a common wheel phase, nor an actual consecutive-prime realization.

## Replay

Feed the 36 marked first-hit templates K from [the fixed-comparison proof](https://github.com/eliottcassidy2000/math/blob/02d4e26671074f28fce577dc11fd76442e6c1aaf/research/gilbreath-width-thirteen-sharp-two-fixed-comparisons.md) into this suffix.

```js
const P=[3,5,7,11,13], M=[[0,8,[0,3,5]],[1,16,[0,2,3,5,6]],[3,2,[0,1,2,4,5]],[4,10,[1,2,5]],[7,4,[1,2,4,6]],[9,8,[2,3,5,6]],[12,8,[2,3,5,6]]];
function eventual(w){let r=w.map(x=>x===null?[1,0]:[0,x]);for(let d=0;r.length;d++){if(r[0][0]||r[0][1]!==1)return d;
 r=r.slice(1).map(([a,b],i)=>{let c=a-r[i][0],d=b-r[i][1];return c<0||c===0&&d<0?[-c,-d]:[c,d]});
 }return w.length;}
const data=[];
for(const [a,b,V] of K){
 const i=V[a[8]]==null?a[8]:V[b[8]]==null?b[8]:-1;if(i<0)continue;
 const c=V[i===a[8]?b[8]:a[8]],t=a[12];
 if(V.some((v,j)=>v==null&&j!==i&&j!==t))throw Error("extra free value");
 if(eventual(a.slice(0,12).map(j=>V[j]))===eventual(b.slice(0,12).map(j=>V[j])))throw Error("equal eventual prefixes");
 function allowed(p,x){
   const H=V.slice();H[i]=x;
   function passes(w){let s=0,z=1;for(const j of w){s=(s+H[j])%p;z|=1<<s;}return z!==((1<<p)-1);}
   if(H[t]!=null)return passes(a)&&passes(b);
   for(let r=0;r<p;r++){H[t]=r;if(passes(a)&&passes(b))return true;}return false;
 }
 data.push([c,P.map(p=>Array.from({length:p},(_,i)=>i).filter(x=>allowed(p,x)))]);
}
for(let r=0;r<15;r++)for(let a=0;a<7;a++)for(let b=0;b<11;b++)for(let d=0;d<13;d++){
 const expected=M.filter(([rr,c,U])=>rr===r&&U.includes(a)).map(x=>x[1]);
 const A=[r%3,r%5,a,b,d],actual=[...new Set(data.filter(([,U])=>U.every((V,i)=>V.includes(A[i]))).map(x=>x[0]))];
 if(expected.join()!==actual.join())throw Error(JSON.stringify([r,a,b,d,actual,expected]));
}
```
