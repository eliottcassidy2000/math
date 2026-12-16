# The sharp radius of a shared translated midpoint stencil can depend on the phase

Require all symmetric pair multipliers in each gap to be in 1,…,R, and additionally require them to be one common shape K translated by a_j in each gap. In the long cap-18 model the exact minimum R for one through four pairs is:
```
depth 0 mod 8: 9,31,49,79
depth 4 mod 8: 9,27,57,93
```
These are different from the [minimum shared stencil diameters](https://github.com/eliottcassidy2000/math/blob/b4d01bdcb7641ae1891885645ce65f4beaf3c7f5/research/gilbreath-symmetric-midpoint-arbitrary-shapes-eight-slot-wheel.md), and from the [unrestricted caps](https://github.com/eliottcassidy2000/math/blob/cea319492911514a9efd16490c9df8c6b0e96a22/research/gilbreath-midpoint-optimal-unrestricted-multiplier-wheel.md) when different gaps may use different shapes. In particular the best common shape for maximum multiplier is not required to minimize diameter.

Both phases have at least seven constant-offset marks, forcing A=0 at p=3,5,7. Take both possibilities at p=2. For each hypothesis (x mod p,B mod p,A mod p) at the four small primes, each distinct midpoint constant has a **set T** of allowed positive multipliers, checked at both signs. These local choices combine by CRT. As above B cannot be zero at any of the four primes, and 2 and 3 force all elements of K into one residue each. Normalize min(K)=0, so K consists of nonnegative multiples of six. At 5 and 7 there are at most two and four distinct residues, respectively. For each candidate common shape within the search cap, intersect T−k for all k in K. The least positive member is the cheapest translation in that gap. The cap is the maximum of these translations plus diam(K). If there is no common possible translation for some gap, discard the hypothesis. This also explains why independently optimizing each midpoint can give a smaller answer: the translation, not the stencil, can vary.

The replay enumerates every smaller candidate via bit intersections. It uses the previously verified residue escape for primes above 7 (set A=B=0); the same prime-forms argument realizes all positive requirements while every true midpoint is forced composite. It gives symmetric probes at distance at most RB with B=o(gap), not a fixed absolute radius and not a certificate of prime consecutiveness.

```js

const rows=[[0,0,4,18,34,34,70,70,70,102,130,150,174,190],[0,4,4,18,34,34,70,70,70,102,130,150,174,174]];
const R=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,p)=>(x%p+p)%p;
function all(C,L){
 const H=[...new Set(C.slice(1).map((c,i)=>(c+C[i])/2))], ps=[2,3,5,7];
 const options=ps.map(p=>R(p).filter(x=>C.every(c=>mod(x+c,p))).flatMap(x=>R(p).slice(1).flatMap(B=>R(p===2?2:1).map(A=>({x,B,A,p})))));
 let states=[[]];for(const o of options) states=states.flatMap(s=>o.map(z=>[...s,z]));
 const bank=states.map(cfg=>H.map(c=>R(L+1).slice(1).reduce((v,t)=>cfg.every(({x,B,A,p})=>mod(x+A+c+B*t,p)&&mod(x+A+c-B*t,p))?v|(1n<<BigInt(t)):v,0n)));
 let best=[null,null,null,null]; const cap=[L+1,L+1,L+1,L+1];
 function walk(Q) {
   let i=Q.length-1,mx=Q.at(-1);
   for(let s=0;s<bank.length;s++){
    let okay=true,hi=0,as=[];
    for(const T of bank[s]){
     let z=T;
     for(let k of Q)z&=T>>BigInt(k);
     if(!z){okay=false;break;}
     const a=(z&-z).toString(2).length-1;hi=Math.max(hi,a);as.push(a);
     if(hi+mx>=cap[i]){okay=false;break;}
    }
    if(okay){cap[i]=hi+mx;best[i]=[cap[i],Q,as,s];}
   }
   if(i===3)return;
   for(let v=mx+6;v<Math.max(...cap.slice(i+1))-1;v+=6){
    let q=[...Q,v];if(new Set(q.map(x=>x%5)).size<=2&&new Set(q.map(x=>x%7)).size<=4&&v<L)walk(q);
   }
 }
 walk([0]);return [H,best,states.length,best.map(x=>x?states[x[3]]:null)];
}
const out=rows.map(C=>all(C,100));
if(out.map(x=>x[1].map(y=>y[0]).join(',')).join(';')!=='9,31,49,79;9,27,57,93')throw Error('caps');
console.log(JSON.stringify(out));
```
