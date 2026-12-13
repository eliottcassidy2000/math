# The first genuinely merged prime-subsequence failure, and a dyadic insertion blind spot

This refines [the skipped-prime witness](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md). It uses the archive's [dyadic donor annulus](https://github.com/eliottcassidy2000/math/blob/bede7609a6a0d27941fcb95edd4500da379a8fbb/01-canon/theorems/THM-3343-shifted-donor-rotation-bisects-exactly-the-dyadic-annuli.md) as an input: its characteristic-two cancellation predicts a loss of information precisely where the repair should be certified. This is an exact finite census and an all-width parity lemma, not a claim for consecutive prime prefixes.

Let the input be odd numbers starting at 3 and let the top half-gaps be `g`. When extending the right-edge tape `d`, the new tape starts at `g` and iterates `x ↦ |x-d_j|`. The full parity shelf starts with all heights in `[0,g]` of parity `g`. Such a shelf stays a parity interval, so tracking its minimum and maximum tests its exact collapse time. **Do not merely evolve its two initial endpoints:** a fold can turn an interior point into the new minimum. A collapse at tick 0 means the shelf was singleton from the outset; a genuine collapse occurs at positive tick. “Clean” means every earlier actual apex is binary and every prefix, including the last, has full shelf collapse.

## Insertion parity

For sorted odd inputs `p_0,...,p_m`, set `q_i=(p_i-3)/2`. Modulo 2 the half-gap absolute-difference apex is
```
A = Σ_(i=0)^m binom(m,i) q_i mod 2.
```
The top half-gaps are first differences of q, and absolute differences become ordinary differences modulo 2. If the *new* number of half-gaps is a power of two, then any one internal insertion is invisible to apex parity: the apex bit is only `(p_m-p_0)/2 mod 2`. Conversely the parity functional has zero sensitivity at every internal coordinate exactly at those widths, by the binary expansion of `(1+z)^m` over F2. For odd entries of fixed ordering this is a statement about the functional, not about what insertion values exist in a given integer gap.

## Finite results

* **53 is earliest for a genuine merge.** Among every prime subsequence starting at 3 and ending at or before 53, the Slack 53 example is the unique nonbinary final apex after a positive-tick collapse with every prefix shelf collapsed. It is also clean. The earlier endpoint 31 is the first merged failure if tick zero is allowed: omissions 13,17,23, final shelf singleton, apex 2. No general implication is claimed above the finite cutoff.
* **41 is a false positive for the endpoint shortcut.** For `3,5,7,11,17,23,29,41`, the last driver is `3,0,0,1,0,0`. Both endpoint trajectories of `{0,2,4,6}` give 3 on tick one, but the actual shelf becomes `{1,3}` and ends at `{0,2}`. All *twelve* possible odd insertions between 3 and 41 give apex 1, prime or composite. Parity supplies oddness (new width 8); exact replay, not parity, supplies the magnitude.
* **Omission budget differs from earliest endpoint.** No zero/one-deletion case through 1999 has a nonbinary apex with every shelf collapsed. For at most two omissions through 499, the earliest collapsed failure is 73 (tick zero; earlier apices binary) and the earliest positive-tick one is 83 (tick two; 73 already failed). Both omit precisely 59 and 67 and are unique at their respective endpoints.
* **The repair at 53 does not recognize primality alone.** The five missing primes all repair to 1, as reported in Slack. Of the sixteen available odd insertions, fourteen give 1, 45 gives 0, and 27 gives 3, worse than the unedited apex 2. Thus the actual deleted primes are sufficient in this witness but not necessary single-repair labels. [Hadamard's cooling calculation](https://github.com/eliottcassidy2000/math/blob/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc/research/hadamard_gilbreath_exact_cooling_deadline_20261213.md) separately shows that inserting 19 repairs the deadline without preventing the jump.

For completeness, if the current shelf is `[a,b]_2` and the driver is c, the successor maximum is `max(|a-c|,|b-c|)`. Its minimum is `a-c` for `c<a`, `c-b` for `c>b`, and `(c-a) mod 2` otherwise. The two branches of the image form a single step-two interval because they share the minimum when both branches exist. That is why the *current* extrema suffice, provided the minimum is recomputed from the whole interval.

## Reinsertion at a dyadic width can make the actual apex worse

[Hardy's non-dyadic reversal](https://github.com/eliottcassidy2000/math/blob/adbed4fba5a3cff894be73b42ed923cfb30e806b/research/hardy_gilbreath_reinsertion_same_parity_breaks_merged_apex_20261213.md) motivates testing exactly the widths at which parity forgets *every* insertion position. Both lists in each comparison below have collapsed shelves at every prefix and binary apices at every proper prefix.

* **Width 8 after insertion:** `3,5,7,11,17,29,53,59,61`. Inserting 59 transforms apex 1 (merge tick 5) into apex 3 (singleton shelf at tick zero). This endpoint/list is the first and is unique at its endpoint among width-8 reversals preserving parity.
* **Width 16 after insertion:** `3,5,7,11,13,17,23,29,31,37,41,43,59,61,67,73,79`. Inserting either 43 or 67 into its respective deletion gives apex 2 instead of 0, and moves the genuine merge from tick 7 to tick 5 in both cases. After the new merge the common height is `1,0,0,4,4,4,3,3,2,2,2,2` including the height at the merge tick. This is the first and unique final list at its endpoint among width-16 same-parity reversals. Its subset of omitted primes differs from the four-omission witness reported independently at the same endpoint.

Neither result conflicts with the parity lemma: knowing that a restored leaf cannot change the apex bit at a dyadic width does not bound the resulting height. Both lists still omit other primes.

## Replay

```js
const primes=[];
for(let p=3;p<=1999;p+=2){
  let ok=true; for(let d=2;d*d<=p;d++) if(p%d===0){ok=false;break;}
  if(ok) primes.push(p);
}
function extend(d,g,literal=false){
  let a=g%2,b=g,v=g,e=[v],t=a===b?0:-1;
  let s=literal?Array.from({length:(g-a)/2+1},(_,j)=>a+2*j):null;
  for(const c of d){
    const A=c<a?a-c:c>b?c-b:(c-a)%2;
    b=Math.max(Math.abs(c-a),Math.abs(c-b)); a=A;
    if(s){
      s=[...new Set(s.map(x=>Math.abs(x-c)))].sort((x,y)=>x-y);
      if(s[0]!==a||s.at(-1)!==b||2*(s.length-1)!==b-a) throw Error("interval");
    }
    v=Math.abs(v-c);e.push(v);
    if(t<0&&a===b)t=e.length-1;
  }
  return [e,t,v];
}
function scan(stop,maxOmit,literal){
  const hits={}; let checked=0;
  function walk(i,p,d,miss,bad,unmerged){
    if(i>=primes.length||primes[i]>stop)return;
    const q=primes[i], [e,t,v]=extend(d,(q-p)/2,literal);
    checked++;
    if(v>1&&!unmerged&&t>=0){
      const tags=["M",...(!bad?["C"]:[]),...(t>0?["P",...(!bad?["PC"]:[])]:[])];
      for(const tag of tags){
        const k=miss.length+tag;
        if(!hits[k]||q<hits[k][0])hits[k]=[q,miss,t,1];
        else if(q===hits[k][0])hits[k][3]++;
      }
    }
    walk(i+1,q,e,miss,bad||v>1,unmerged||t<0);
    if(miss.length<maxOmit)walk(i+1,p,d,[...miss,q],bad,unmerged);
  }
  walk(1,3,[],[],false,false); return [checked,hits];
}
const one=scan(1999,1,false),two=scan(499,2,false),all=scan(53,14,true);
function eq(x,y){if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify(x));}
eq(one,[45451,{}]);
eq(two,[134137,{"2M":[73,[59,67],0,1],"2C":[73,[59,67],0,1],"2P":[83,[59,67],2,1]}]);
eq(all,[16383,{"3M":[31,[13,17,23],0,1],"3C":[31,[13,17,23],0,1],"5M":[53,[13,19,23,31,37],1,1],"5C":[53,[13,19,23,31,37],1,1],"5P":[53,[13,19,23,31,37],1,1],"5PC":[53,[13,19,23,31,37],1,1]}]);
function apex(s){
  let row=s.map((p,i)=>i&&((p-s[i-1])/2)).slice(1);
  while(row.length>1)row=row.slice(1).map((p,i)=>Math.abs(p-row[i]));
  return row[0];
}
function insertions(s){
  const a=[];
  for(let p=5;p<s.at(-1);p+=2)if(!s.includes(p))a.push([p,apex([...s,p].sort((a,b)=>a-b))]);
  return a;
}
eq(insertions([3,5,7,11,17,23,29,41]),[9,13,15,19,21,25,27,31,33,35,37,39].map(n=>[n,1]));
eq(insertions([3,5,7,11,17,29,41,43,47,53]).filter(([,a])=>a!==1),[[27,3],[45,0]]);
```
