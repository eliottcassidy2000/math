# Early composite probes, and a barrier after freeing a third terminal gap

For the five marked Gilbreath alias core classes in the [prior finite sieve](https://github.com/eliottcassidy2000/math/blob/cb6978aac860798c3fbe1f59e8e8c53e9f0c5ccb/research/ramanujan-gilbreath-five-two-free-tail-cores-through-1e16.md), the terminal arithmetic check can change from trial factoring to **strong base-2 compositeness witnesses**. On the 13 surviving rows across the one-free-tail audit through 10^17 and the two-free-tail audit through 10^16, offsets **2 and 6** suffice together. This is post-sieve verification, not a replacement for the underlying sieve.

If the base-2 report is treated as a bit, let a valid rejection be distinguishable from hypothetical all-pass even under the stated fault on either vector. A fixed bank uses distinct offsets required by every residual row. The sharp profiles (size first, then earliest last offset among minimum-size banks) are:

| Report fault | Size | Earliest last offset at that size | Attaining bank |
|--|--:|--:|--|
| None | 2 | 6 | 2, 6 |
| One marked erasure | 3 | 216 | 2, 6, 216 |
| One unknown wrong bit | 5 | 224 | 0, 2, 6, 216, 224 |

With one erasure and **four** probes, offset 14 is enough: use 0,2,6,14. The absolute earliest last offset is 14 in this case, even with unlimited budget. These are Hamming separation from the all-pass vector, not claims that faulty arithmetic itself can be trusted. The common eligible offsets are 0,2,6,14,30,212,216,224,510. Check all 512 subsets; a row must show at least 1, 2 or 3 failures respectively.

## Three gaps free independently in both windows

Remove the last retained point in each of the two arms of the two-free-tail core. This gives another necessary condition, with 11+11 retained points for width 13 and 13+13 for width 15. With a wheel through 37 and prime tests through 3000, **all five new cores are excluded through 10^15**. Only four starts survive the prime tests (including the separate small-start check). A single base-2 test at offset **212** rejects all four, as does 510. Among offsets required by all four residual rows, 212 is the earliest possible *last* probe of any bank: at the first survivor, every required offset through 62 is actually prime, and the next required offsets 66 and 74 are not common to the two surviving classes. For the first survivor individually, **66 is the exact first composite required offset**. This is stronger than a base-2 pass at earlier sites: full recursive prime certificates verify all six earlier sites.

The distinction with the [bounded trial-factor packing test](https://github.com/eliottcassidy2000/math/blob/084c4788ee5a08e6607962127bf19f3c8623c5d3/research/gilbreath-six-early-required-offsets-sharp-survivor-bank.md) is that the witness here provides deterministic compositeness but need not provide a factor. Different rows and a different predicate give a different packing graph. As in [Odlyzko's original collar computation](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf#page=5), preserve the exact neighbourhood necessary for the test; here pruning wanted offsets changes the residual rows, unlike merely truncating the post-sieve report. These cover five named marked placements at finite heights, not all placements or Gilbreath's leading wall.

## Replay

Use the sieve function `run` and arrays `T,S,J,R` from the prior finite sieve linked above. In the following audit, `a` is a base-2 witness iff the first power is neither ±1 and none of its successive squarings are −1 before the final Fermat exponent. No probabilistic primality claim is needed.

```js
function pow(a,e,n){let u=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)u=u*a%n;return u}
function fail(n){let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++}
 let u=pow(2n,d,n); if(u===1n||u===n-1n)return false;
 for(let i=1;i<s;i++){u=u*u%n;if(u===n-1n)return false}return true}
const z=T.map(a=>{let m=a.length/2;return a.filter((_,j)=>j<m-2||(j>=m&&j<a.length-2))});
const expected=[{"wheel":37,"phases":306432,"tested":41294019,"k0passed":1993773,"left":["244514543812307"],"tiny":[]},{"wheel":37,"phases":561792,"tested":75705656,"k0passed":3580189,"left":["590853305265317","613010142928277","73923111895727"],"tiny":[]},{"wheel":37,"phases":30720,"tested":4139752,"k0passed":99798,"left":[],"tiny":[]},{"wheel":37,"phases":29376,"tested":3958660,"k0passed":96588,"left":[],"tiny":[]},{"wheel":37,"phases":277200,"tested":37354774,"k0passed":1116226,"left":[],"tiny":[]}];
const rows=(A,L)=>A.flatMap((a,i)=>L[i].left.map(n=>[a,BigInt(n)]));
const old=[...rows(T,J),...rows(S,R)];
function bank(H,k){
 const c=H[0][0].filter(d=>H.every(([a])=>a.includes(d)));
 const all=[];
 for(let j=1;j<(1<<c.length);j++){
  const b=c.filter((d,i)=>j>>i&1);
  if(H.every(([a,n])=>b.filter(d=>fail(n+BigInt(d))).length>=k))all.push(b)
 }
 all.sort((a,b)=>a.length-b.length||a.at(-1)-b.at(-1));
 return [all[0],Math.min(...all.map(a=>a.at(-1)))];
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!eq([1,2,3].map(k=>bank(old,k)),[[[2,6],6],[[2,6,216],14],[[0,2,6,216,224],224]]))throw Error("bank");
function small(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(let i=0;i<z.length;i++){
 const {tiny,...r}=expected[i];
 if(!eq(run(z[i],10n**15n,3000,37),r))throw Error("wheel");
 for(let n=1;n<=3000;n++)if(z[i].every(d=>small(n+d)))throw Error("small");
}
if(!eq(bank(rows(z,expected),1),[[212],212]))throw Error("third-gap bank");
const P={"2":[],"3":["2",["2"]],"5":["2",["2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","3"]],"17":["3",["2"]],"23":["5",["2","11"]],"29":["2",["2","7"]],"31":["3",["2","3","5"]],"37":["2",["2","3"]],"43":["3",["2","3","7"]],"47":["5",["2","23"]],"53":["2",["2","13"]],"59":["2",["2","29"]],"61":["2",["2","3","5"]],"67":["2",["2","3","11"]],"71":["7",["2","5","7"]],"89":["3",["2","11"]],"149":["2",["2","37"]],"269":["2",["2","67"]],"271":["6",["2","3","5"]],"311":["17",["2","5","31"]],"683":["5",["2","11","31"]],"1063":["3",["2","3","59"]],"1289":["6",["2","7","23"]],"1847":["5",["2","13","71"]],"2549":["2",["2","7","13"]],"2579":["2",["2","1289"]],"4027":["3",["2","3","11","61"]],"5099":["2",["2","2549"]],"6449":["3",["2","13","31"]],"9613":["2",["2","3","89"]],"10177":["7",["2","3","53"]],"12757":["2",["2","3","1063"]],"13159":["3",["2","3","17","43"]],"22937":["3",["2","47","61"]],"38737":["5",["2","3","269"]],"76543":["3",["2","3","12757"]],"387371":["2",["2","5","38737"]],"487649":["3",["2","7","311"]],"2981059":["7",["2","3","269","1847"]],"8667457":["17",["2","3","7","6449"]],"264305759":["7",["2","271","487649"]],"820518603397":["2",["2","3","22937","2981059"]],"244514543812307":["2",["2","149","820518603397"]],"244514543812309":["2",["2","3","7","11","10177","8667457"]],"8782849993":["5",["2","3","7","683","76543"]],"35131399973":["2",["2","8782849993"]],"1053941999191":["12",["2","3","5","35131399973"]],"244514543812313":["3",["2","29","1053941999191"]],"244514543812321":["7",["2","3","5","4027","9613","13159"]],"5286115181":["2",["2","5","264305759"]],"244514543812337":["3",["2","7","59","5286115181"]],"244514543812369":["7",["2","3","2579","5099","387371"]]};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const marked=new Set([2n]);
function pr(n){
 if(marked.has(n))return;
 const [b,f]=P[String(n)],a=BigInt(b);let rem=n-1n;
 for(const v of f){const q=BigInt(v);pr(q);
  if(rem%q||gcd((pow(a,(n-1n)/q,n)+n-1n)%n,n)!==1n)throw Error("order");
  while(rem%q===0n)rem/=q;
 }
 if(rem!==1n||pow(a,n-1n,n)!==1n)throw Error("prime certificate");
 marked.add(n)
}
const n=244514543812307n;
for(const d of [0n,2n,6n,14n,30n,62n])pr(n+d);
if(!fail(n+66n))throw Error("first hit");
```

The Pratt checks use a fully factored n−1 and exact modular orders. They prove primality by forcing the base to have order n−1; the Euler group of a composite n has smaller order.
