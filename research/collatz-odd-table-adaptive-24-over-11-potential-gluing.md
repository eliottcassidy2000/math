# Adaptive 24/11 odd-table transport and stationary-potential terminal gluing

**New all-depth bound (finite exact computer certificate + induction).** The common reverse Collatz transport of h odd inverses costs at most floor((24h+43)/11), or floor((24h+52)/11) with a unit at the end when the endpoints have one additional common ternary digit. The slope 24/11=2.181818... is strictly below the 11/5 established independently by [Kaczynski](https://github.com/eliottcassidy2000/math/commit/d68891511a2fcac26465c8bbd9fb5482fd0bb5dd), [Euclid](https://github.com/eliottcassidy2000/math/commit/e27603ae2a0bbaca91170fcd24fd2922d57d7fbc), [Hadamard](https://github.com/eliottcassidy2000/math/commit/b96563b9b1fa7cf8071aa5f568778689d721ba6e), and [our independent adaptive cover](https://github.com/eliottcassidy2000/math/commit/06716e9048e85c6dc502d9cdf2ab00fb20551372). This is not a Collatz descent certificate.

Let D_j(x) be the minimum unit-preserving length of j odd reverse blocks (2^e x-1)/3, e>=1, x unit mod 3^(j+1). It is <=4j by choosing one of the first two eligible exponents at each step. Define B_0={1,2}, B_j as those lifts of B_(j-1) with D_j>floor(24j/11). Their exact cardinalities j=1..22 are
2,6,16,44,122,243,608,1537,3837,9483,9699,17988,33071,58517,99608,158560,12013,5798,2431,763,173,0.
Hence every unit address has some affordable block of <=22 odd inverses. The 23-digit input requirement is exact for this finite certificate. Unlike repeatedly taking the worst packet, the variable word length has no per-packet overhead.

Whenever the remaining depth is at least 22, choose an affordable block. If it consumes all the remaining digits, ordinary transport needs integrality at the last step, not a terminal unit; otherwise the two or more endpoints share an extra digit and are simultaneously units before continuing. After fewer than 22 remain, glue Euclid's stronger short terminal estimate onto this adaptive compiler; no need to keep the entire 23-digit chamber for those last moves. For 0<=s<=21 direct integer comparison gives
11 floor((11s+18)/5)-24s <=43,
11 floor((11s+22)/5)-24s <=52.
Every block contributes at most 24/11 per odd inverse. The residual constants telescope to the asserted floors. The bound applies to arbitrary h, without extending the finite table. It also applies to the modular signed opposite rail by negating residues.

## Exact replay
Compute D_j for j<=15 by backward minimum sweep in the cyclic powers-of-two order. For j>=16 evaluate only newly lifted bad addresses and only ask the budget decision, not their full cost. Memoize on (j,x,budget). This is a bounded search by strict decrease in j; base D_15 is exact. All arithmetic below is exact integer arithmetic in JS safe range.

```js
let old=new Uint8Array([255,0,0]),bad=[1,2],counts=[];
for(let h=1;h<=15;h++){
 let m=3**(h+1),p=2*m/3,arr=new Uint8Array(m);
 arr.fill(255);
 let y=1,best=Infinity;
 for(let i=0;i<4*h;i++)y=2*y%m;
 for(let j=p+4*h;j>=0;j--){
  if(j<p)arr[y]=best-j;
  if(y%3===1&&old[(y-1)/3]!==255)best=Math.min(best,j+old[(y-1)/3]);
  y=y%2===0?y/2:(y+m)/2;
 }
 let next=[];
 for(let x of bad)for(let k=0;k<3;k++){
  let v=x+k*m/3;
  if(arr[v]>Math.floor(24*h/11))next.push(v);
 }
 bad=next;counts.push(bad.length);old=arr;
}
let base=old,caches=Array.from({length:23},()=>new Map());
function can(h,x,b){
 if(b<h)return false;
 if(h===15)return base[x]<=b;
 let key=x+":"+b,cache=caches[h];
 if(cache.has(key))return cache.get(key);
 let m=3**(h+1),y=x;
 for(let e=1;e<=b-h+1;e++){
  y=2*y%m;
  if(y%3===1){
   let z=(y-1)/3;
   if(z%3&&can(h-1,z,b-e)){cache.set(key,true);return true;}
  }
 }
 cache.set(key,false);return false;
}
for(let h=16;h<=22;h++){
 let next=[];
 for(let x of bad)for(let k=0;k<3;k++){
  let v=x+k*3**h;
  if(!can(h,v,Math.floor(24*h/11)))next.push(v);
 }
 bad=next;counts.push(bad.length);
 for(let c of caches)c.clear();
}
if(counts.join()!=="2,6,16,44,122,243,608,1537,3837,9483,9699,17988,33071,58517,99608,158560,12013,5798,2431,763,173,0")throw Error(counts);
```

A separate stricter 11/5 test (budget floor((11j-1)/5)) extinguishes at 21, and 35/16 at 22. Neither is as strong as 24/11. The 13/6 test was not completed; its unresolved frontier exceeded 200,000 after 17. Riemann's entropy lower slope remains 1.64179.... The more efficient address transport may still raise physical height, as shown by Erdos's exact pair theorem; no-drop needs the independent ballot.

## Three independent archive mechanisms
- [Curried tournament contact grammar](https://github.com/eliottcassidy2000/math/commit/9fef90553e5c648af46adb87480d226adc2f9b4b): an exact recursive state may have a cheaper acceptance grammar than full enumeration; tail DP retains all available words.
- [Reflected Farey ternary prefix code](https://github.com/eliottcassidy2000/math/commit/893e418291c7d165b4e278922cb541ceb4e6d47e): variable-depth cylinder partition, not a uniform number of moves per cell.
- [Inverse-fiber Ferrers entropy](https://github.com/eliottcassidy2000/math/commit/6c835029e07a0191c5cb21007db591705c90c1c1): the same composition-count capacity gives the lower bound and warns against identifying cheaper transport with descent.
