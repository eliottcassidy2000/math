# Large sharp tents force prime-power scales to be powers of 3 or 5

The [105-wheel certificate](https://github.com/eliottcassidy2000/math/blob/9b021663404007616747380e3915ac5fe364ef9e/research/gilbreath-sharp-tents-coprime-105-scale-threshold.md) eliminates scales coprime to 3·5·7 for q≥32. Run the same normalized rising-prefix test on 3·5·11 instead. All 80 unit phases modulo 165 die by increment 52. Since the first q increments of any sharp tent are exactly 1,2,…,q in absolute value, this rules out every scale coprime to 165 for q≥52.

Together, for prime q≥53 and first prime >11, a sharp tent scale must be divisible by **3, or 5, or both 7 and 11**. Indeed a scale indivisible by 3 or 5 must share a factor with each of 105 and 165. In particular, a prime-power scale can only be a power of 3 or 5. The two exclusion certificates do not require consecutiveness. They do not claim that either surviving prime-power family occurs.

The same entrance and initial half-gap are used for the entire prefix; the transition below iterates all sign choices and never joins two locally valid words. Here the state comprises height and current label modulo 165 for each initial half-gap. Both initial zero-height gaps are checked before the first signed transition.

```js
const P=165,Q=P*P,mod=(x)=>((x%P)+P)%P,good=t=>t%3&&t%5&&t%11;
const U=Array.from({length:P},(_,i)=>i).filter(good);

function dead(r){
 const M=Array.from({length:P},(_,i)=>i).filter(m=>good(mod(1+2*m))&&good(mod(1+4*m)));let F=M.map(m=>new Set([mod(1+4*m)]));
 for(let q=0;q<=52;q++){
  if(!F.some(a=>a.size))return q;
  const h=q+1;
  F=F.map((set,j)=>{const m=M[j],out=new Set();for(const k of set){const z0=(k/P)|0,t0=k%P;for(const d of [-h,h]){const z=mod(z0+d),t=mod(t0+2*(m+r*z));if(good(t))out.add(P*z+t);}}return out;});
 }
 return null;
}
const d=U.map(r=>dead(r));if(d.length!==80||d.some(x=>x===null)||Math.max(...d)!==52)throw Error("bad mod165 certificate");console.log("all 80 phases die by step 52");
```
