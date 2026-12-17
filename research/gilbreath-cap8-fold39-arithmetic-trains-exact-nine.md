# Equal-step repetition of cap-eight fold-39 signatures is exponentially expensive

The [arbitrary-window packing](https://github.com/eliottcassidy2000/math/blob/34062cc7047f738cea13bb1426d9d8b2cd10b309/research/ramanujan-gilbreath-cap8-fold39-many-window-sharp-asymptotic-order.md) permits unrelated gaps between starts. Here fix a single marked word A, B, or C from the [six-signature result](https://github.com/eliottcassidy2000/math/blob/55761ef6e07c1d0333c3d7059272901347870b44/research/gilbreath-cap8-fold39-billion-spacing-and-1e21-sieve.md), and repeat it at starts x, x+D, …, x+(k−1)D. Reversing the word does not change any answer because reflection interchanges the ends of the train. The six start classes imply M=223092870 divides D.

## Exact modular steps

| k | A | B | C |
| ---: | ---: | ---: | ---: |
| 2 | 1784742960 | 1784742960 | 1784742960 |
| 3 | 311671001662020 | 78419151640830 | 311671001662020 |
| 4 | 143910374648370330 | 3231442048922497410 | 143910374648370330 |
| 5 | 63333647606614615230 | 116214168909224876490 | 116214168909224876490 |
| 6 | 62387947120993515441420 | 590352605814297660283950 | 305299540842794458470510 |
| 7 | 7621756849694344521184020 | 7621756849694344521184020 | 7621756849694344521184020 |
| 8 | 149960586658787805195495280080 | 500150733440054677038480562140 | 149960586658787805195495280080 |
| 9 | 5565873104769732685815713558730 | 17054255163299212848941695183440 | 5565873104769732685815713558730 |

These are *least steps*, not total spans; multiply by k−1 for the span. The nonuniform triple spans only 163542359400, versus 156838303281660 for the cheapest same-word equal-step triple. The cheapest triple is B or its reversal, whereas A and C win at length four. At length seven all three words tie, even though only B and C individually force the step to absorb prime 53 before the remaining tests.

## Necessary primorial and sufficient finite test

Start from the [common-start gluing card](https://github.com/eliottcassidy2000/abstract-structures/blob/bde5ebc1b093051326681cd3b472022af00f2b24/abstract-concepts/common-start-occupancy-of-translated-prime-words.md). Let ν_p be the number of occupied residues of the 41 literal offsets. For p not dividing D, the local forbidden set is a union of k-point intervals in the coordinate scaled by D⁻¹. It covers the ring exactly when the largest cyclic gap between scaled offsets is at most k. If p divides D the offset set is merely repeated, hence is admissible. For p>188, ν_p=41, so any p in (188,k+40] *must* divide D. On the other hand taking D divisible by every prime ≤41k suffices. In particular the least D for a prescribed word is exp(Θ(k)), unlike the unrestricted packing span. This uses the prime number theorem on the primorial bounds only; it does not address a prime-tuple existence theorem.

The following exact replay computes the table. At a testing prime, extract every compulsory factor first, then sieve the normalized multiplier by the remaining proper masks. Merge the sparsest masks by CRT up to modulus 2×10⁹ before testing all remaining masks. The interval endpoint 10¹⁰ is only a search ceiling, and every reported case has a witness below it. Normal-number arithmetic is on small residues or quotient indices; the physical step is BigInt.

```js
const w=["1212313212331333234231243242313321234321",
"1212313212331333234233432423133212342121",
"1233132123313332342312432423133212342121"];
const M=223092870n,P=[];
for(let p=2;p<=41*9;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
for(let k=2;k<=9;k++)for(const word of w){
 const a=[0];for(const h of word)a.push(a.at(-1)+2*Number(h));
 let b=M;const masks=[];
 for(const p of P.filter(p=>p>23&&p<=41*k)){
   const vals=new Uint8Array(p);vals[0]=1;
   for(let d=1;d<p;d++){
     let inv=1;while(d*inv%p!==1)inv++;
     const s=[...new Set(a.map(x=>x*inv%p))].sort((a,b)=>a-b);
     let g=p+s[0]-s.at(-1);
     for(let j=1;j<s.length;j++) g=Math.max(g,s[j]-s[j-1]);
     vals[d]=+(g>k);
   }
   const count=vals.reduce((a,b)=>a+b,0);
   if(count===1)b*=BigInt(p);else if(count<p)masks.push([p,vals,count]);
 }
 const m=masks.map(([p,vals,count])=>{
   const r=Number(b%BigInt(p));
   return [p,Uint8Array.from({length:p},(_,j)=>vals[j*r%p]),count];
 }).sort((a,b)=>a[2]/a[0]-b[2]/b[0]);
 let h=1,s=[0],j=0;
 for(;j<m.length&&h*m[j][0]<2e9;j++){
   const [p,mask]=m[j],next=[];
   for(const z of s)for(let x=z;x<h*p;x+=h)if(mask[x%p])next.push(x);
   h*=p;s=next;
 }
 let best=1e10,found=false;
 for(const r of s)for(let x=r||h;x<=best;x+=h)
   if(m.slice(j).every(([p,v])=>v[x%p])){best=x;found=true;break;}
 if(!found)throw new Error("raise search ceiling");
 const D=b*BigInt(best);
 for(const p of P.filter(p=>p<=41*k)){
   let union=new Set(), d=Number(D%BigInt(p));
   for(let j=0;j<k;j++)for(const x of a)union.add((x+j*d)%p);
   if(union.size===p)throw new Error("bad witness");
 }
 console.log(k,String(D));
}
```

This is a modular sharp bound for restricted repeat patterns. It bounds any actual train of sufficiently large prime starts but does not prove that the sharp templates occur among primes or address the unrestricted Gilbreath wall.
