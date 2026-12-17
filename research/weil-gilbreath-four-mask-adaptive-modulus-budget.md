# Four palette bits: adaptive recovery saves three reads mod 3, but does not move the 11 or 17 thresholds

Use the [fixed four-mask model and banks](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md): a read (s,S), with 0≤s≤15 and S a subset of the four bits, returns the product of max(1,s+1−4j) over the retained active bits j, reduced mod q. One adversarial residue can be wrong. Separately repeated reports are allowed. The next read may now depend on previous responses.

| Modulus | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Optimal adaptive worst-case reads | 8 | 6 | 5 | 7 | 5 | 5 | 5 | 5 | 4 |

Thus the [fixed mod-3 budget of eleven](https://github.com/eliottcassidy2000/abstract-structures/blob/265714261e8f499f5dabffccaa871c0fdbc2fae9/abstract-concepts/gilbreath-mod-three-zero-reports-do-not-save-reads.md) drops to **eight** with feedback, even allowing a wrong response to be any of the three symbols. Feedback does **not** lower the least modulus for four reads (11), or for three (17). For two reads two initially unspent hypotheses cannot be distinguished.

## Exact decision recurrence

Keep disjoint mask sets A and B: A is consistent without an error and B is consistent with one already spent. For the truth fiber U of the next response, the exact successor is
```
(A ∩ U, (B ∩ U) ∪ (A \ U)).
```
Success is at most one surviving mask; otherwise some allowed row must succeed for every response. Rows are deduplicated by their complete truth vectors, not their ranks, marginal alphabets, or guarded masks. Even impossible responses are harmless since an empty successor succeeds. The finite replay below returns optimal budgets and then checks each winning strategy on every true mask, error position and substituted symbol, including honest plays.

Safe prunes: with d reads left, a depth-d q-ary tree has at most q^d leaves, and distinct input masks must have disjoint possible transcripts; each zero-error survivor has 1+d(q−1) transcript continuations and each spent survivor has one, padding any early stop. With two reads left, two zero-error survivors can always coexist: report the first mask's truthful response, then the second mask's truthful response to the resulting query. Each hypothesis incurs at most one error. With one read left, even a single unspent survivor cannot coexist with any second candidate.

For the three-read threshold this last two-step argument implies the first read must itself be injective, irrespective of feedback. Below 16 there are not enough symbols; at 16 the fixed-bank note excludes every legal single row (one can instead enumerate the 256 choices). At 17 its injective row can be read three times. The four-read lower checks include q=2 and all composites through 10.

## What transfers, and what doesn't

The [ragged parity audit](https://github.com/eliottcassidy2000/math/blob/5961e22421fbdf27d59c5686b000577d847dc9ea/research/weil-ragged-parity-components-adaptive-one-fault-exact-budget.md) also exploits learning *when* the error has been spent, but has independent binary factor blocks, so its dimension formula is not used here. The [Petersen two-cut audit](https://github.com/eliottcassidy2000/math/blob/105bf1d6667e50170a16a332d7781123bc07d3a1/research/weil-petersen-two-cut-isometry-and-sharp-budget-stability.md) uses fixed named cuts all at once; the correct analogue with feedback here is the two status sets, not a static cut-distance lower bound. This is an abstract finite mask audit, not evidence of prime occurrence or control of the Gilbreath wall.

## Replay

```js
function solve(q,D){
const C=16, F=(1<<C)-1;
const keys=new Map();for(let s=0;s<16;s++)for(let S=0;S<16;S++){
 const v=Array.from({length:C},(_,x)=>{let y=1%q;for(let j=0;j<4;j++)if((x&S)>>j&1)y=y*Math.max(1,s+1-4*j)%q;return y;});
 const parts=Array(q).fill(0);for(let i=0;i<C;i++)parts[v[i]]|=1<<i;
 if(!keys.has(v.join()))keys.set(v.join(),{s,S,v,parts});
}
const rows=[...keys.values()], memo=new Map(), choices=new Map();
const pc=n=>{let c=0;while(n){n&=n-1;c++}return c};
const key=(a,b,d)=>a+b*65536+d*4294967296;
function go(a,b,d){if(pc(a|b)<=1)return true;if(!d||pc(a)*(1+d*(q-1))+pc(b)>q**d)return false;
 // With two reads and viable states x,y with unspent errors, adversary can keep both.
 if(d<=2&&pc(a)>=2)return false;
 if(d===1&&a)return false;
 const k=key(a,b,d);if(memo.has(k))return memo.get(k);
 for(let i=0;i<rows.length;i++){const r=rows[i];let ok=true;for(const U of r.parts){if(!go(a&U,(b&U)|(a&~U),d-1)){ok=false;break;}}
 if(ok){memo.set(k,true);choices.set(k,i);return true;}}
 memo.set(k,false);return false;
}
const yes=go(F,0,D);const printable=[];
if(yes){
 for(let x=0;x<16;x++)for(let error=-1;error<D;error++)for(let wrong=0;wrong<q;wrong++){
  let a=F,b=0;
  for(let d=D;d>0&&pc(a|b)>1;d--){
   const r=rows[choices.get(key(a,b,d))];
   const v=D-d===error?wrong:r.v[x], U=r.parts[v];
   [a,b]=[a&U,(b&U)|(a&~U)];
  }
  if((a|b)!==(1<<x))throw Error('strategy simulation');
 }
}
if(yes){const make=(a,b,d,last)=>{if(pc(a|b)<=1)return;const r=rows[choices.get(key(a,b,d))];if(last.length<=1)printable.push([last,r.s,r.S]);for(let j=0;j<q;j++){const U=r.parts[j];make(a&U,(b&U)|(a&~U),d-1,[...last,j]);}};make(F,0,D,[]);}
return {q,D,yes,memo:memo.size,rows:rows.length,printable};
}
const expected=[8,6,5,7,5,5,5,5,4];
if(solve(2,4).yes)throw Error("mod 2");
for(let q=3;q<=11;q++){
 const d=expected[q-3];
 if(solve(q,d-1).yes||!solve(q,d).yes)throw Error("budget mod "+q);
}
```

AI-assisted finite analysis.

## Two wrong reports modulo five: seven adaptive reads, nine fixed

The [fixed all-fault budget](https://github.com/eliottcassidy2000/math/blob/7ed41df3e99c9b083d877fa4a59a2520ce39ae23/research/heraclitus-gilbreath-mod-five-four-mask-all-fault-budgets.md) is nine for two errors. The exact adaptive optimum is **seven**. Use one mask set V_h per count of errors spent, including h=0. For a reported fiber U, update V'_h=(V_h∩U)∪(V_{h−1}\\U), taking V_{−1}=∅. Generalizing the two-step prune, if the two most flexible surviving inputs have remaining allowances a and b, at most a+b queries cannot separate them: report the second input's truthful value for up to a queries, then the first's truthful value for the rest. This argument holds on the actual adaptive branch. The volume prune counts all continuations with at most the remaining error budget, with multiplicity binom(d,j)(q−1)^j at exactly j errors after padding. All prunes therefore give necessary conditions, while the recurrence itself is exact.

The six-read exclusion visited 2,083 memoized states after prunes. The seven-read construction used 14,024 memoized states (both dead ends and retained branches) and was independently walked for every input and allowed error transcript, with 4,088 terminal plays. The peer [adaptive modulus-threshold result](https://github.com/eliottcassidy2000/abstract-structures/blob/c80b12b6a7ee8e70289ac230e46649bd02026eb0/research/gilbreath-four-mask-adaptive-modulus-thresholds.md) also optimizes the clean branch at one error; that is a different budget from this worst-case two-error result.

```js
function audit(q,D,T){
 const F=65535,rows=[],seen=new Set();
 for(let s=0;s<16;s++)for(let S=0;S<16;S++){
  const P=Array(q).fill(0);
  for(let x=0;x<16;x++){let v=1%q;for(let j=0;j<4;j++)if((x&S)>>j&1)v=v*Math.max(1,s+1-4*j)%q;P[v]|=1<<x;}
  if(!seen.has(P.join())){seen.add(P.join());rows.push(P);}
 }
 const pc=new Uint8Array(F+1);for(let i=1;i<=F;i++)pc[i]=1+pc[i&(i-1)];
 const vol=Array.from({length:D+1},()=>Array(T+1).fill(1));
 for(let d=1;d<=D;d++)for(let t=1;t<=T;t++)vol[d][t]=vol[d-1][t]+(q-1)*vol[d-1][t-1];
 const mem=new Map(), key=(V,d)=>V.join()+","+d;
 const next=(V,U)=>V.map((x,j)=>(x&U)|(j?V[j-1]&~U:0));
 const count=V=>V.reduce((n,x)=>n+pc[x],0);
 function go(V,d){
  if(count(V)<=1)return true;
  if(!d)return false;
  let pair=0,n=0,cap=0;
  for(let h=0;h<=T;h++){const c=pc[V[h]];pair+=Math.min(2-n,c)*(T-h);n=Math.min(n+c,2);cap+=c*vol[d][T-h];}
  if(d<=pair||cap>q**d)return false;
  const k=key(V,d);if(mem.has(k))return mem.get(k)!==null;
  for(const P of rows)if(P.every(U=>go(next(V,U),d-1))){mem.set(k,P);return true;}
  mem.set(k,null);return false;
 }
 const initial=[F,...Array(T).fill(0)], possible=go(initial,D);
 let leaves=0;
 if(possible)for(let x=0;x<16;x++){
  function walk(V,d,t){
   if(count(V)<=1){if(V.reduce((a,b)=>a|b,0)!==(1<<x))throw Error("misdecode");leaves++;return;}
   const P=mem.get(key(V,d));if(!P)throw Error("missing query");
   for(const U of P){const cost=+(!(U&(1<<x)));if(cost<=t)walk(next(V,U),d-1,t-cost);}
  }
  walk(initial,D,T);
 }
 return {possible,states:mem.size,leaves};
}
if(audit(5,6,2).possible||!audit(5,7,2).possible)throw Error("two-error budget");
```
