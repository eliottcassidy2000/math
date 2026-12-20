# The cap-five depth-20 templates are two reflected squares

[Littlewood's cap-five theorem](https://github.com/eliottcassidy2000/math/blob/d008968373ce81a4d590fafae3d7205c0af7b893/research/littlewood-gilbreath-cap-five-prime-euler-sharp-cooling-wheel.md) makes depth 20 the sharp conditional cooling bound for a 40-prime, 32-label Euler tour whose full gaps are at most ten. There are exactly **eight** normalized depth-20 possibilities, all locally admissible. None can be all prime with start at most **10^19**. Therefore every actual Euler tour of this kind starting in that range cools by depth **14**. This is an exclusion, not an attainment claim at depth 14 or a bound on other gap caps.

## Two four-state families

Start from the published normalized offset word, using indices 0 through 39:
```
0,2,8,14,24,30,32,42,50,54,60,68,74,80,84,92,98,102,110,120,128,138,140,150,152,162,170,180,182,192,200,204,212,218,222,224,228,234,242,252
```
Independently either (i) add 4 at index 3 or (ii) add (4,8,4) at indices (16,17,18). These two commuting edits give four variants with exactly the same labeled Euler input bits (every offset change is a multiple of four). Reflect each of the four words by x -> 252-x and reverse their order; that is the other four-state family. These eight words are exactly the eight depth-20 leaves of the wheel-through-19 replay. The replay also yields 1,714 distinct locally admissible normalized words at all cooling depths, compared to 2,886 admissible leaves before normalization.

Within one family the 42-site union does not cover all residues at any prime: only primes at most 42 require checking. It has exactly 308 shared start classes modulo 41#. The reflected family has the same count. The union of both families already covers all residues modulo 3, so the two families have no common start phase even on that small wheel. The joint admissibility of one four-state family refers to a shared residue class, not simultaneous realization as four different consecutive windows at one absolute start.

## Height exclusion

Generate the allowable start classes separately for each word through 47#. Replay their progressions to 10^19. In forward binary-edit order (none, second edit, first edit, both), followed by the corresponding reflections, the candidate counts are:
```
2747827, 3906999, 4496387, 6393317, 2747917, 3907144, 4496462, 6393387
```
All 35,089,440 have a composite site with a prime divisor at most 359. The smallest surviving start class representative across every word is 170587751809, so a prime cannot equal any divisor used in the final sieve. Starts at or below the early wheel exception were already excluded in Littlewood's replay. The remaining possible cooling depths in that replay are 4,5,6,7,8,10,11,14. This new height exclusion does not remove the conditional sharpness at unbounded height.

To recover the template list, insert `if(t===20) console.log(Array.from(A,v=>v-A[0]).join(","));` after the full-leaf cooling loop in the pinned replay. The eight lines are distinct; the injection is not needed for the arithmetic below. A direct height replay is:
~~~js
const base=[0,2,8,14,24,30,32,42,50,54,60,68,74,80,84,92,98,102,110,120,128,138,140,150,152,162,170,180,182,192,200,204,212,218,222,224,228,234,242,252];
const words=[];
for(let e=0;e<4;e++){
 const x=base.slice();
 if(e&2)x[3]+=4;
 if(e&1){x[16]+=4;x[17]+=8;x[18]+=4}
 words.push(x);
}
words.push(...words.map(x=>x.map(y=>252-y).reverse()));
const primes=Array.from({length:358},(_,i)=>2+i)
 .filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const U=[...new Set(words.slice(0,4).flat())], union=[...new Set(words.flat())];
const nres=(x,p)=>new Set(x.map(v=>v%p)).size;
if(U.length!==42||primes.some(p=>p<=42&&nres(U,p)===p)||
   primes.filter(p=>p<=41).reduce((s,p)=>s*(p-nres(U,p)),1)!==308||nres(union,3)!==3)
 throw Error("family phases");
const X=10n**19n, ans=[];
for(const x of words){
 let M=1n,R=[0n], tested=0;
 const good=p=>{let a=new Uint8Array(p).fill(1);for(const g of x)a[(p-g%p)%p]=0;return a};
 for(const p of primes.filter(p=>p<=47)){
   const P=BigInt(p),a=good(p),S=[];
   for(const r of R){
     const start=Number(r%P),step=Number(M%P);
     for(let k=0;k<p;k++)if(a[(start+k*step)%p])S.push(r+BigInt(k)*M);
   }
   M*=P;R=S;
 }
 if(R.some(a=>a<=359n))throw Error("divisor exception");
 const q=primes.filter(p=>p>47), masks=q.map(p=>[good(p),Number(M%BigInt(p))]);
 for(const a of R){
   if(a>X)continue;
   const stop=Number((X-a)/M),s=q.map(p=>Number(a%BigInt(p)));
   tested+=stop+1;
   for(let k=0;k<=stop;k++){
     let j=0;while(j<q.length&&masks[j][0][(s[j]+k*masks[j][1])%q[j]])j++;
     if(j===q.length)throw Error("surviving candidate");
   }
 }
 ans.push(tested);
}
if(ans.join()!=="2747827,3906999,4496387,6393317,2747917,3907144,4496462,6393387")
 throw Error("height census");
~~~
