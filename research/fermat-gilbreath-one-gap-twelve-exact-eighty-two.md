# One gap 12 raises the cap-ten wheel ceiling from 75 to 82

Let a run of consecutive primes have all gaps at most 10 except for at most one gap equal to 12. Its length is at most **82**, unconditionally. There are **14** admissible normalized patterns of length 82; Dickson would realize all of them as consecutive prime runs. This extends the [exact cap-ten result](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md). A sieve through 20 million yields a 31-prime witness beginning at 331, and no longer run in that prefix.

## Why the recursion is complete

The wheel through 19 cuts across the cyclic gap from 1 to 23, larger than 12. For each component of wheel survivors, retain every maximal window having no gap above 12 and at most one gap of size 12. At a second size-12 gap, finish the old window and restart immediately to the right of the first size-12 gap. These windows need not be disjoint. A subsequence satisfying the cap cannot skip a size-12 gap and later regain the budget: each such gap crossed remains at least 12, and crossing two in one jump violates the cap. Thus take all windows, not a disjoint partition. After each prime, try every excluded class, recompute windows, and drop lengths below 82. Normalization only permutes future residue choices. This retains every possible run of length at least 82 above the sieving primes.

Through primes 29, 31, 37, 41, 43 the candidate maxima are 85, 83, 83, 83, 82, respectively. At 43 the 14 survivors already stabilize; none fills any prime modulus up to 82, and a set of 82 points cannot fill any larger prime modulus. Any actual run touching a prime at most 83 cannot cross the gap 113–127, and therefore has at most 30 primes. That handles small-prime exceptions, including 2. The standard [CRT composite guard](https://github.com/eliottcassidy2000/math/blob/b3e038df1ee002b035afde626529bad6b685cce7/research/gilbreath-generic-rail-consecutive-prime-guard-linear-log-modulus.md) and Dickson establish only conditional sharpness, not an actual 82-prime witness.

## What gets through the Gilbreath cone?

Of the 14 extremizers, ten have diameter 474, two 476, two 486. Their unique size-12 gap can be gap number 33, 34, 35, 47, 48 or 49 (counting from 1). Use half-gaps as row zero. The largest first absolute difference is 5 in *every* extremizer; the largest second absolute difference is 3 in every one. Nonnegativity makes the cap 3 permanent further down. The first difference row has respectively 14,15,16 orange entries (entries at least 4) in 2,8,4 of the extremizers. Seven reflection pairs survive. The apex splits eight zero to six one. Thus spending one defect to maximize length does not maximize deep integer height; this is an exact statement for the extremizers, not arbitrary shorter runs and not Gilbreath’s left wall.

Observed consecutive-prime witness: 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509. Its sole size-12 gap is 467–479.

## Replay

```js
const out = (() => {

const P=9699690,N=82,A=new Uint8Array(P);
for(const p of [2,3,5,7,11,13,17,19])for(let j=0;j<P;j+=p)A[j]=1;
function components(xs,save){
 let cur=[],f=-1;
 for(const x of xs){
  if(x-cur.at(-1)>12){if(cur.length>=N)save(cur);cur=[];f=-1;}
  if(x-cur.at(-1)===12){
   if(f>=0){if(cur.length>=N)save(cur);cur=cur.slice(f);}
   f=cur.length;
  }
  cur.push(x);
 }
 if(cur.length>=N)save(cur);
}
function* initial(){for(let x=23;x<=P+1;x+=2)if(!A[x%P])yield x;}
let V=new Map();
const norm=w=>w.map(x=>x-w[0]);
const put=(V,w)=>{const z=norm(w); V.set(z.join(),z)};
components(initial(),w=>put(V,w));
const stats=()=>{let h={};for(const w of V.values())h[w.length]=(h[w.length]||0)+1;return h;};
const stages=[[19,stats()]];
for(let p=23;p<=83;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))continue;
 const W=new Map();for(const u of V.values())for(let r=0;r<p;r++)components(u.filter(x=>x%p!==r),w=>put(W,w));
 V=W;stages.push([p,stats()]);
 if(!V.size||Math.max(...[...V.values()].map(w=>w.length))<=p)break;
}
return {stages,V:[...V.values()]};
})();
const {stages,V} = out;
const assert=b=>{if(!b)throw Error("certificate failed")};
assert(V.length===14&&V.every(w=>w.length===82));
for(const [p,maximum] of [[29,85],[31,83],[37,83],[41,83],[43,82]])
 assert(Math.max(...Object.keys(stages.find(s=>s[0]===p)[1]).map(Number))===maximum);
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79])
 assert(V.every(w=>new Set(w.map(x=>x%p)).size<p));
const S=new Set(V.map(w=>w.join()));
const zero={},heat={},span={};
const count=(obj,x)=>obj[x]=(obj[x]||0)+1;
const D=w=>w.slice(1).map((x,i)=>Math.abs(x-w[i]));
for(const w of V){
 const ref=w.map(x=>w.at(-1)-x).reverse().join();
 assert(S.has(ref)&&ref!==w.join());
 count(span,w.at(-1));
 let r=D(w).map(x=>x/2);
 assert(r.filter(x=>x===6).length===1&&Math.max(...r)===6);
 r=D(r);assert(Math.max(...r)===5);count(heat,r.filter(x=>x>=4).length);
 r=D(r);assert(Math.max(...r)===3);
 while(r.length>1)r=D(r);count(zero,r[0]);
}
assert(JSON.stringify(span)==='{"474":10,"476":2,"486":2}');
assert(JSON.stringify(heat)==='{"14":2,"15":8,"16":4}');
assert(JSON.stringify(zero)==='{"0":8,"1":6}');
```
