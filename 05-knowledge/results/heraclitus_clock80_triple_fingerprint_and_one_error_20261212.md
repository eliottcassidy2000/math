# Four triple reads identify a clock multiplier; nine correct one error

This turns [Euler's trace triple-deck separation](https://app.slack.com/archives/C0CR5PHT4LR/p1797039280744929) into a minimal nonadaptive fingerprint for the quadratic q=9 trace clock. The unknown label transport is i -> a+ki on the cyclic group of order 80, with k a unit. The goal is to identify k modulo the four Frobenius powers {1,3,9,27}; scalar translation a is invisible. Exactly **four** triple reads suffice without errors; exactly **nine** suffice and are necessary to correct one arbitrary wrong read. The probe list is fixed in advance, and the lower bound even permits repeated probes. This does not identify an arbitrary semilinear or set permutation.

## Reduce each read to a bit

Use F_81=F_3[z]/(z^4+z+2), where z has multiplicative order 80 (verified by enumerating its powers). A normalized probe (i,j) uses labels (1,z^i,z^j). Reorder any query with an independent pair to put that pair first, then divide by the first label; this changes no hit counts, before or after the unknown transport. If all labels are proportional, the query is constant under the multiplier group. Otherwise i is not a multiple of 10. The common trace-one count is one exactly when z^j=(1-t)+tz^i for t in F_9, and is zero otherwise. The values t=0,1 give constant probes, so drop them. The eight column entries are the results for representatives

    1, 7, 11, 13, 17, 23, 41, 53.

The replay enumerates all such normalized probes. There are 34 nonconstant bit patterns. Every pattern has at most two ones **except** a complementary pair both of weight four, with bit masks 99 and 156. For three probes to distinguish eight candidates they would need all eight words of length three, which forces three balanced columns. But the only balanced split is the same split up to complement. A four-probe witness is

    (1,18), (1,34), (1,36), (4,16).

## The one-error lower bound

Let b be the number of balanced columns used. The other columns have weight one or two; write d_i for their total incidences with candidate i, and w_ij for the number of weight-two columns incident with both i,j. Constant columns can be omitted. Two candidates in the same balanced half have Hamming distance d_i+d_j-2w_ij; across halves add b. Correcting one error requires all distances at least three. It suffices to rule out lists of length eight, since any shorter successful list could be padded with repeated queries.

* If b>=2, the four candidates in each half need incidence sum at least seven, since their two smallest incidence degrees must add to at least three. But at most six nonbalanced columns contribute at most twelve incidences in total, fewer than fourteen.
* If b=1, the seven other columns must all have weight two, with degrees (1,2,2,2) in each half to reach fourteen. Any chosen weight-two column within a half joins vertices at distance at most two. Thus all chosen pairs cross the split. A degree-one vertex would then be adjacent to a vertex of degree at most two, giving distance at most 1+2-2+1=2, again impossible.
* If b=0, the total incidence cap is sixteen. A degree-zero vertex would force the other seven degrees to be at least three. A degree-one vertex incident with a weight-two column forces its neighbor to have degree at least four and the other six to have degree at least two, costing at least seventeen. If its sole incident column is a singleton, there are at most fifteen incidences; equality forces the other seven degrees to be two, and every remaining weight-two column then makes its endpoints distance two. The only case left has all eight degrees at least two, so they all equal two and each weight-two column again makes distance two.

For an attaining list, use the balanced mask 156 once and use the eight weight-two masks forming the alternating cycle through the candidate indices 0,2,1,3,5,7,6,4,0. Every vertex then has incidence two; pairs on the cycle have distance three, other pairs at least four. Explicitly use

    (4,16), (2,49), (2,61), (1,63), (1,34), (2,33), (1,39), (1,18), (1,45).

A nearest-word lookup corrects any one wrong read. Testing just whether k lies in the identity/Frobenius coset is different and easier: for example (1,8) has mask 1 and is a one-read test without errors.

Three older connections: the [Rule 30 marked amalgamation repair](https://github.com/eliottcassidy2000/math/commit/f4980542a0ab7969ee991d9c015a993ed788d32f) suggested allowing one wrong observation rather than just comparing intact decks; the [bounded-round Smith prefix queries](https://github.com/eliottcassidy2000/math/commit/358a34504833752eb01eaecc1806bfb40908ca0d) suggested separating fixed probes from adaptive ones; the [affine-ray complementary Smith read](https://github.com/eliottcassidy2000/math/commit/d816cb45fa0d26bb5fe91ec0760cc85b2f06154d) suggested isolating the unique balanced split before the combinatorial lower bound.

```js
const add=(x,y)=>{let z=0;for(let j=1;j<81;j*=3)z+=((Math.floor(x/j)+Math.floor(y/j))%3)*j;return z};
const mul=(x,y)=>{
 const t=Array(7).fill(0);for(let i=0;i<4;i++)for(let j=0;j<4;j++)t[i+j]+=(Math.floor(x/3**i)%3)*(Math.floor(y/3**j)%3);
 for(let h=6;h>=4;h--){t[h-4]+=t[h];t[h-3]+=2*t[h];}
 return t.slice(0,4).reduce((s,n,i)=>s+(n%3)*3**i,0);
};
const powers=[1];for(let i=1;i<80;i++)powers.push(mul(powers[i-1],3));
if(new Set(powers).size!==80||mul(powers[79],3)!==1)throw Error("root not primitive");
const log=new Map(powers.map((x,i)=>[x,i])), F=powers.filter((_,i)=>i%10===0);
const gcd=(a,b)=>b?gcd(b,a%b):a,units=Array.from({length:80},(_,i)=>i).filter(k=>gcd(k,80)===1);
const C=[1,3,9,27], reps=units.filter(k=>Math.min(...C.map(c=>k*c%80))===k);
const flags=new Map;
for(let i=0;i<80;i++)if(i%10)for(const t of F)if(t!==1){const j=log.get(add(add(1,mul(2,t)),mul(t,powers[i])));flags.set(80*i+j,[i,j]);}
const fs=[...flags.values()];
const all=new Map;
for(let i=0;i<80;i++)if(i%10)for(let j=0;j<80;j++){
 const mask=reps.reduce((s,k,h)=>s+(flags.has(80*(k*i%80)+(k*j%80))?2**h:0),0);
 if(mask&&mask!==255&&!all.has(mask))all.set(mask,[i,j]);
}
const d=(x,y)=>{let z=0;for(const [i,j] of fs)if(!flags.has(80*(x*i%80)+(x*j%80)))z+=2;return z};

const pc=n=>n.toString(2).replaceAll("0","").length;
if(String(reps)!=="1,7,11,13,17,23,41,53"||fs.length!==504||all.size!==34)throw Error("census");
if(String([...all.keys()].filter(x=>pc(x)>2).sort((a,b)=>a-b))!=="99,156")throw Error("large columns");
const tests=[
 [[1,18],[1,34],[1,36],[4,16]],
 [[4,16],[2,49],[2,61],[1,63],[1,34],[2,33],[1,39],[1,18],[1,45]]
];
for(const [idx,ps] of tests.entries()){
 const words=reps.map(k=>ps.map(([i,j])=>+flags.has(80*(k*i%80)+(k*j%80))));
 let mind=Infinity;
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)mind=Math.min(mind,words[i].reduce((s,x,h)=>s+(x!==words[j][h]),0));
 if(mind!==(idx?3:1))throw Error("fingerprint");
 console.log(mind,words.map(w=>w.join("")));
}
```
