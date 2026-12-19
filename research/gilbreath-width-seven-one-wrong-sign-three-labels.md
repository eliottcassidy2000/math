# One wrong sign creates a three-label width-seven audit fiber

Keep trusted parity and the [corrected span trit](https://github.com/eliottcassidy2000/math/blob/7bced42e842b05c0c1bd11ec422235ca78dd0764/research/gilbreath-cap14-one-corrected-span-trit-mixed-faults.md) in the cap-14 model. At width seven, the following three admissible words can give the same reported direction log when one sign may be wrong. They already have **three distinct first-positive-hot labels**.

```
word                 true sign log (−,tie,+ written 0,1,2)   left heights
2 1 5 4 3 2 1         020000201111011201102                  2 1 3 0 3 0 3
4 3 5 4 3 2 3         020002201111011201102                  4 1 1 0 1 0 1
6 3 5 4 3 2 1         020000001111011201102                  6 3 1 0 1 0 1
```
Take the first displayed sign log as the reported log. The other two differ in precisely one location each, at distinct sites (top-row last comparison, and depth-one first comparison). All words have parity 0110101, compressed span 7,10,10 respectively, and the same trusted tag 1. Their first positive depths with height >1 are 2, none, and 1. Each has at most two ordinary gaps above 8. For admissibility it suffices to test primes 2,3,5,7 because there are eight marked sites. The replay below checks them directly.

No single binary read can separate these three labels. Two fresh boundary bits suffice for this *named fiber*: the second bits at left depth one and depth two. They return (0,1), (0,0), and (1,0) respectively. Neither is a trusted sign read. If the only fault is in the reported sign log, those two answers classify the displayed words. This is a counterexample to treating a repaired sign transcript as having only two candidates, not a claim that these are the only candidates in every audit fiber. The middle word occurs on actual consecutive primes starting at 1,155,929. The other two are admissible templates; Dickson with an individual CRT guard prime for every omitted odd site would realize them. Nor does this audit concern the special wall at prime 2.

```js
const words=[[2,1,5,4,3,2,1],[4,3,5,4,3,2,3],[6,3,5,4,3,2,1]];
const sign=[], left=[];
for(const w of words){
 let offs=[0];for(const x of w)offs.push(offs.at(-1)+2*x);
 for(const p of [2,3,5,7])if(new Set(offs.map(x=>x%p)).size===p)throw ["wheel",w,p];
 let a=w,s="",l=[];
 while(a.length){l.push(a[0]);const d=a.slice(1).map((x,i)=>x-a[i]);s+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
 if(w.map(x=>x&1).join("")!=="0110101"||(5-w.reduce((s,x)=>s+(x>>1),0))%3!==-2)throw w;
 sign.push(s);left.push(l);
}
for(const s of sign.slice(1))if([...s].filter((x,j)=>x!==sign[0][j]).length!==1)throw sign;
if(left.map(l=>[l[1]>>1&1,l[2]>>1&1].join("")).join()!=="01,00,10")throw left;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
let p=1155929,P=new Set([p]);for(const a of words[1]){p+=2*a;P.add(p);}
for(let n=1155929;n<=p;n++)if(prime(n)!==P.has(n))throw ["not consecutive",n];
```
