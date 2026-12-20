# Exact one-lie adaptive budgets on all four elliptic optimum boards

The four totals are **26, 74, 97, 299** in translation order G, C31, C5, and trivial. The last two close the one-read gaps in the [clean-depth product lower bound](https://github.com/eliottcassidy2000/math/blob/0b2505235ae1c62747930970b1f2d6cabd6d320b/research/nemenyi-elliptic-one-lie-clean-depth-product-budgets.md). This is a finite model for the labeled orientations, not a claim about rational elliptic rank.

The important distinction: neither an 11-read bound for clean paths alone nor a 12-read total bound alone guarantees that **one tree** attains both. The replay below gives one tree simultaneously: at most 11 reads on every truthful path and at most 12 on every path with one false answer. Reaching read 12 certifies that a lie has occurred. This shared certificate, not just two minima, is what composes.

[Shannon's independent simultaneous-budget replay](https://github.com/eliottcassidy2000/math/blob/b881086c08a674caf08745b6e3805b619fca5291/research/shannon-elliptic-one-lie-simultaneous-clean-and-dirty-budget.md) gives the same joint bounds and totals. The certificate below separately exercises every possible error position and gives its truthful-path histogram.

## Composition

Write m for the number of free bits and r for the number of 60-word sectors. The four pairs (m,r) are (7,1),(31,1),(37,2),(138,2). The [signed coordinate isometry](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md) transports the same tree to the corner.

Read free bits twice, tiebreaking the first disagreement. If there is one, spend at most 2m+1+7r total (remaining reads noiseless, including any unfinished free bits). If there is no disagreement, all those answers were correct. Process the sectors in order using the joint tree. If no sector uses read 12, cost is at most 2m+11r. If sector i uses it, the previous sectors took at most 11 each, and all later sectors are now noiseless: total at most 2m+11(i−1)+12+7(r−i)≤2m+11r+1. Thus the lower bound from the clean adversary and one flipped final answer is attained on every board.

Three physical copies per ordinary coordinate suffice: any query after three copies can be simulated by majority. The unrestricted board still allows the two singleton sites to be reread, as in the [physical-repeat theorem](https://github.com/eliottcassidy2000/math/blob/dbc00950d270f5b73b8ae1086a03f9ab03ec07b9/research/hardy-elliptic-one-lie-sharp-physical-rereads.md). Without rereads the unrestricted one-error model remains impossible. We count total physical queries, not just repeats.

## Joint replay

A and B are sets of words compatible with zero and exactly one mismatch. If a depth-d state still has A nonempty, a truthful path is allowed only d−1 further reads. The recurrence keeps both answers when possible, uses the usual one-error weight bound, and explicitly rejects every nonterminal clean state at depth 1. Saturating both constraints leaves an actual tree: the replay routes all 60 words with the lie at each of 12 possible positions or nowhere (780 trials). Truthful paths have lengths 7,8,9,10,11 with multiplicities 4,28,8,12,8.

```js
const certificate = function(){
 const W=[];for(let s=0;s<20;s++)for(const l of [9,10,11]){let w=0;for(let j=0;j<l;j++)w|=1<<((s+j)%20);W.push(w);}
 const full=(1n<<60n)-1n;
 const S=Array.from({length:20},(_,i)=>W.reduce((m,w,k)=>m|(((w>>i)&1)?1n<<BigInt(k):0n),0n));
 const memo=new Map();let visits=0;
 const tab=Array.from({length:256},(_,i)=>i.toString(2).replace(/0/g,"").length);
 function pc(x){if(!x)return 0;let q=Number(x&0xffffffffn),r=Number(x>>32n);return tab[q&255]+tab[(q>>>8)&255]+tab[(q>>>16)&255]+tab[q>>>24]+tab[r&255]+tab[(r>>>8)&255]+tab[(r>>>16)&255]+tab[r>>>24];}
 function wins(a,b,d,root=false){
  const pa=pc(a),pb=pc(b);
  if(pa+pb<=1)return true;
  if(!d||pa&&(d===1||pa>2**(d-1))||(d+1)*pa+pb>2**d)return false;
  const key=a|(b<<60n)|(BigInt(d)<<120n);
  if(memo.has(key))return memo.get(key)!==false;
  visits++;
  const qs=[];
  for(let i=0;i<(root?1:20);i++){
   let a1=a&S[i],a0=a^a1,b1=(b&S[i])|a0,b0=(b&~S[i])|a1;
   const z0=d*pc(a0)+pc(b0),z1=d*pc(a1)+pc(b1);
   if(a0===a&&b0===b||a1===a&&b1===b)continue;
   if(Math.max(z0,z1)<=2**(d-1)&&Math.max(pc(a0),pc(a1))<=2**(d-2))qs.push([Math.max(z0,z1),z0>=z1,a0,b0,a1,b1,i]);
  }
  // When d=1 and a=0, the child clean-count check is 0 <= 1/2.
  qs.sort((x,y)=>x[0]-y[0]);
  for(const [,sw,a0,b0,a1,b1,i] of qs){
   if(sw?wins(a0,b0,d-1)&&wins(a1,b1,d-1):wins(a1,b1,d-1)&&wins(a0,b0,d-1)){memo.set(key,i);return true;}
  }
  memo.set(key,false);return false;
 }
 // memo stores query indices for successes, including index 0.
 function solve(){return wins(full,0n,12,true);}
 if(!solve()) throw Error("no certificate");
 function run(x,lieAt){
 let a=full,b=0n,d=12,count=0;
 while(pc(a)+pc(b)>1){
  const key=a|(b<<60n)|(BigInt(d)<<120n);
  const i=memo.get(key);
  if(typeof i!=="number")throw Error("missing strategy");
  let bit=(W[x]>>i)&1;
  if(count===lieAt)bit^=1;
  const s=bit?S[i]:full^S[i];
  b=(b&s)|(a&~s);a&=s;d--;count++;
  if(count>12|| count===12 && a)throw Error("depth or lie flag");
 }
 if((a|b)!==(1n<<BigInt(x)))throw Error("wrong decoded word");
 return count;
 }
 const truth={};let worst=0,trials=0;
 for(let x=0;x<60;x++){
 const d=run(x,-1);truth[d]=(truth[d]??0)+1;
 for(let L=-1;L<12;L++){trials++;worst=Math.max(worst,run(x,L));}
 }
 return {truth,worst,trials,visits};
};
console.log(certificate());
```
