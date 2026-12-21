# Sharp cap 70 at row six without indexed reads

Extend [Cauchy's rank-free cap 71 at row five](https://github.com/eliottcassidy2000/math/blob/88d9a1cf81bc76e729e9cf7a0d8e62f312ec481a/research/cauchy-gilbreath-rank-free-sharp-cap71-depth-five.md) on the same prime panel from 3 through 16,290,089. Keep its 122,188-jump witness chain unchanged, along with its 39 proper-divisor checks and four extra primes. **24 additional proper-divisor checks and one extra prime** suffice to prove the sharp cap 70 at row six. No indexed parity or exact gaps are needed for the upper bound. This is a different observation model from the [eight-bit exception-patch optimum](./erdos-gilbreath-cap70-mod3-eight-bit-optimum.md).

A concurrent [certificate by Cauchy](https://github.com/eliottcassidy2000/math/blob/44af80fe8fb5fe6ff8492ae6dac79a467ee24f75/research/cauchy-gilbreath-rank-free-sharp-cap70-depth-six.md) uses mod 5 to eliminate the four low-maximum templates before placement. It needs only ten extra proper-divisor checks and the same extra prime. The replay below independently certifies the bound with mod 3 alone in template generation, at the higher certificate cost stated above.

## Pullback and placement

All previous caps are inherited. A forbidden apex at row six equals 71, so it descends from a row-three cell of height at least 71. That row-three root has an adjacent top pair whose difference is at least 71, because at each nonnegative absolute-difference node at least one parent is at least as large as its child. To enumerate the roots, position that large pair at any of the three possible top edges, fill the two other slots, and enforce the prior caps and the mod-3 condition. Extend on the left or right one gap at a time, retaining only cells that can still feed a 71. The counts at widths 4,5,6,7 are **356, 1,140, 2,680, 7,048**.

There is a new placement issue: four of these words have maximum half-gap only 72, including (72,72,1,72,72,72,72). One cannot just reuse the seven marked transitions for gaps at least 74. Instead choose the **first maximum** of each word, and place that letter in every consecutive pair of ordered **witness primes** with span large enough, including ordinary unmarked witness jumps and the four known extra primes. This is complete because a true consecutive gap cannot cross an interior witness prime. Positivity fixes all other endpoint positions once that letter is placed. Remove words outside the panel or meeting a multiple of 3, with the top word starting at 3 verified separately. That leaves 94,508 distinct placements. Only 112 survive the old arithmetic checks; the 25 new checks kill all of them. A greedy set cover produced these checks, so this is not a minimum-cost claim.

The new prime, 4,652,579, also extends Cauchy's sharpness example: the seven consecutive half-gaps beginning at 4,652,353 are (77,3,4,6,9,8,6), whose sixth apex is 70.

## Standalone extension replay

This program reconstructs the same witness chain and old check list. It uses the cap profile proved in the cited row-five certificate as a lemma and verifies the new cap and its sharp local witness. The sieve constructs and verifies prime witnesses; the actual elimination tests only the selected witness primes and proper divisors.

```js
const N=16290089, bad=new Uint8Array(N+1);
for(let p=3;p*p<=N;p+=2)if(!bad[p])for(let q=p*p;q<=N;q+=2*p)bad[q]=1;
const prime=p=>p===2||(p>=3&&p%2===1&&!bad[p]);
const marks=[[2010733,2010881],[4652353,4652507],[7230331,7230479],[8421251,8421403],[11113933,11114087],[13626257,13626407],[15203977,15204131]];
const checks=[[4652347,7],[11113927,11],[15204137,13],[8421247,59],[15203971,19],[8421409,17],[4652515,5],[11114095,5],[13626409,2003],[15204139,103],[4652345,5],[11113925,5],[4652509,17],[11114089,7],[8421245,5],[8421419,0],[13626247,53],[4652531,13],[11114111,1559],[2010883,7],[7230329,223],[8421427,7],[7230485,5],[2010731,317],[4652527,11],[11114107,17],[11114123,0],[4652351,11],[11113931,29],[13626419,23],[4652549,11],[15203959,89],[15203975,5],[15204133,7],[4652519,349],[11114099,191],[8421401,401],[11114129,13],[4652551,0],[11114137,47],[4652561,881],[4652567,0],[13626233,1543]];
const C=[77,74,73,72,72,71],chain=new Set([3]),cts=[];
let pos=3;
for(const [u,v] of [...marks,[N,N]]){
 if(!prime(u)||!prime(v))throw Error("marked primality");
 let c=0;
 while(pos<u){
  let z=Math.min(u,pos+146);
  while(!prime(z))z--;
  if(z<=pos)throw Error("chain");
  pos=z;chain.add(z);c++;
 }
 pos=v;chain.add(v);cts.push(c);
}
if(String(cts)!=="14856,19726,19321,8959,20256,18960,11911,8192"||chain.size!==122189)throw Error("chain count");
const composite=new Set;
for(const [x,d] of checks){
 if(d===0){if(!prime(x))throw Error("prime check");chain.add(x);}
 else{if(x%d||d<=1||d>=x)throw Error("divisor");composite.add(x);}
}
function f(w,through){
 const a=w.slice();
 for(let r=1;r<w.length;r++)for(let i=0;i<w.length-r;i++){
  a[i]=Math.abs(a[i]-a[i+1]);
  if(r<=through&&a[i]>C[r])return -1;
 }
 return a[0];
}
const wheel=w=>[1,2].some(s=>w.every(h=>(s=(s+2*h)%3)!==0));

let root=new Map;
for(let h=0;h<3;h++)for(let x=1;x<=77;x++)for(let y=1;y<=77;y++){
 if(Math.abs(x-y)<71)continue;
 for(let u=1;u<=77;u++)for(let v=1;v<=77;v++){
  const z=[u,v];z.splice(h,0,x,y);
  if(f(z,3)>=71&&wheel(z)) root.set(z.join(),z);
 }
}
let T=[...root.values()], sizes=[T.length];
for(let k=4;k<=6;k++){
 const next=new Map;
 for(const w of T)for(let x=1;x<=77;x++)for(const v of [[x,...w],[...w,x]])
  if(f(v,k===6?5:k)>=71&&wheel(v))next.set(v.join(),v);
 T=[...next.values()];sizes.push(T.length);
}
const cp=[...chain].sort((a,b)=>a-b), mp=new Map;
for(let h=72;h<=77;h++){
 const list=[];
 for(let j=1;j<cp.length;j++)if(cp[j]-cp[j-1]>=2*h)list.push([cp[j-1],cp[j]]);
 mp.set(h,list);
}
const seen=new Map;
for(const w of T){
  const i=w.indexOf(Math.max(...w));
   for(const [u,v] of mp.get(w[i]))for(let t=u;t+2*w[i]<=v;t+=2){
    const q=[t-2*w.slice(0,i).reduce((a,b)=>a+b,0)];
    for(const h of w)q.push(q.at(-1)+2*h);
    if(q[0]>3&&q.at(-1)<=N&&q.every(x=>x%3))seen.set(q.join(),q);
   }
}

const empty=q=>!q.some(x=>composite.has(x))&&!q.slice(0,-1).some((a,i)=>{
 for(let x=a+2;x<q[i+1];x+=2)if(chain.has(x))return true;
 return false;
});
const pending=[...seen.values()].filter(empty);
const more=[[11114105,5],[4652503,691],[8421425,5],[15203969,11],[13626245,5],[13626421,739],[4652525,5],[7230487,11],[8421413,7],[11114083,23],[11114135,5],[4652539,983],[4652579,0],[2010709,17],[2010899,11],[4652545,5],[4652281,359],[4652537,701],[4652543,7],[4652573,31],[7230295,5],[11113861,11],[11114119,389],[11114131,7],[15204143,1951]];
for(const [x,d] of more){
 if(d===0){if(!prime(x))throw Error("new prime");chain.add(x);}
 else{if(d<=1||d>=x||x%d)throw Error("new divisor");composite.add(x);}
}
if(pending.some(empty)||String(sizes)!=="356,1140,2680,7048"||seen.size!==94508||pending.length!==112)throw Error("rank-free replay");
for(const [p,want] of [[[3,5,7,11,13,17,19,23],1],[[4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652579],70]]){
 for(let i=0;i<p.length;i++){
  if(!prime(p[i]))throw Error("local prime");
  if(i) for(let z=p[i-1]+1;z<p[i];z++)if(prime(z))throw Error("local gap");
 }
 if(f(p.slice(1).map((x,i)=>(x-p[i])/2),5)!==want)throw Error("local row six");
}
console.log({sizes,placed:seen.size,pending:pending.length,more:more.length});

```
