# Four early prime-wheel cuts suffice in the wall-free Gilbreath panel

Use the identical measured input and cut menu 1 through 9 of the [six-cut theorem](https://github.com/eliottcassidy2000/math/blob/ccb6ec87c75abe24ab5d71703f91728d77736ac6/research/heraclitus-gilbreath-wall-free-six-wheel-cuts-sharp.md): source cap 36, starting prime 3, source residues modulo 8 and off-wall residues through depth 64. No wall colors or exact source lengths are read.

If a cut tests divisibility by every prime through **13**, four cuts are enough, and the only four-cut banks are **{3,5,7,8} and {4,5,7,8}**. Even a full primality test cannot reduce that to three cuts in this menu, nor add a third optimal four-cut bank. A wheel ending at 11 cannot achieve four. This is about the number of cut sites, not about pricing each named divisibility test.

## Proof

Reuse the 19 full-suffix splice witnesses from the six-cut theorem. Recompute the set of cuts at which each reconstructed mark fails each stronger test. These witnesses rule out every three-cut bank even under primality, and all four-cut banks under the wheel through 11. For each of primality and the wheel through 13, they leave exactly four four-cut candidates. Test these with the exact marked right-diagonal recurrence through prefix 65. Retain the running prime mark exactly until the last cut, which handles the small-prime equality exceptions. Merge only after keeping the bad-wall flag, and never compare a positive-depth wall color. Exactly the two displayed banks eliminate bad states. The separate wheel-free full-row argument at depth 64 is unchanged; its off-wall part is independently replayed below.

The lower bounds concern only the first-nine menu under the stated measured inputs. They do not count individual predicates and are not claims about the infinite Gilbreath conjecture.

## Replay

To avoid copying the large splice fixture, take the JavaScript from the linked six-cut theorem, delete its final `console.log(verify());`, and append:

```js

const primeReject=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return true;return false;};
const wheel=P=>p=>P.some(q=>p!==q&&p%q===0);
function exactScan(K,bank,test){
 let data=[], live=[{d:[],p:3,bad:false}];
 const last=bank.at(-1)??0, check=new Set(bank);
 for(let n=1;n<=K;n++){
   data=step(data,actual[n-1]); const next=new Map();
   for(const {d,p,bad} of live) for(let u=data[0]%8||8;u<=36;u+=8){
     const mark=p+2*u;
     if(check.has(n)&&test(mark))continue;
     const f=step(d,u);
     if(f.some((x,j)=>j&&n!==j+1&&(x-data[j])%8))continue;
     const danger=bad||f.at(-1)>1;
     const phase=n>=last?0:mark;
     const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger);
     if(!next.has(key))next.set(key,{d:f,p:phase,bad:danger});
   }
   live=[...next.values()];if(!live.length)throw Error("no actual tape");
 }
 return live.some(s=>s.bad);
}
for(let c of certificates)checkSplice(c);
function candidate(k,test){
 const masks=certificates.map(({edits})=>{
  const a=actual.slice(0,9);for(const [i,u] of edits)if(i<9)a[i]=u;
  let p=3;return a.map(u=>test(p+=2*u));
 });
 return subsets(k).filter(b=>masks.every(f=>b.some(i=>f[i-1])));
}
if(candidate(3,primeReject).length||candidate(4,wheel([3,5,7,11])).length)throw Error("splice lower bound");
const answers=[];
for(const test of [wheel([3,5,7,11,13]),primeReject]){
 const shortlist=candidate(4,test);
 const hits=shortlist.filter(b=>!exactScan(65,b,test));
 if(shortlist.length!==4||JSON.stringify(hits)!==JSON.stringify([[3,5,7,8],[4,5,7,8]]))throw Error("bank classification");
 answers.push({shortlist,hits});
}
if(scan(N,[],false).row64!==1)throw Error("binary reset");
console.log(answers);

```


## Composition with fifteen supplied rows

Both four-site banks also work with the [fifteen-row handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/f6ad41b412788eca50a446393c1d362bab8612dd/abstract-concepts/gilbreath-wall-free-predicate-lookahead-frontier.md). That handoff needs only the certified initial three half-gaps (1,1,2) and wall bounds through depth 15. Keep the same exact right-diagonal scan, set its truncation to 15, set the bad flag if an append at n≤3 disagrees with (1,1,2)_n, and test a wall bound only for n≤16. The 13-wheel bank {3,5,7,8} eliminates the last bad state at append **21** (one remains or more at append 20); the bank {4,5,7,8} first clears at **26**. Boundedness, uniqueness of the inferred seed, and the same measured first fifteen off-wall rows meet all hypotheses of the existing tail replay. Consequently the number of bundled sites stays at four even without the measured colors after row 15. The lower bound with the stronger row-64 data applies unchanged.

The only change to `exactScan` is the truncated step and danger line; the following wrapper reuses the function's source to specify those changes for the replay:

```js
const scan15=Function("actual","step","return ("+exactScan.toString()
 .replace("const danger=bad||f.at(-1)>1;","const danger=bad||(n<=16&&f.at(-1)>1)||(n<=3&&u!==[1,1,2][n-1]);")+")")(actual,(old,u)=>{
 const d=[u];for(let j=0;j<Math.min(old.length,15);j++)d.push(Math.abs(d[j]-old[j]));return d;
});
const test13=wheel([3,5,7,11,13]);
for(const [b,k] of [[[3,5,7,8],21],[[4,5,7,8],26]]){
 if(!scan15(k-1,b,test13)||scan15(k,b,test13))throw Error("fifteen-row handoff");
}
```
