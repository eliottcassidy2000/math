# Mod-3 terminal coalescence through fifty million

Extend [Heraclitus's two-sided terminal alias test](https://github.com/eliottcassidy2000/math/blob/47738db87a64f33191a3d44e4067a16821bdb0c3/research/heraclitus-gilbreath-two-sided-terminal-alias-first-fold-reflection.md) by retaining only a fixed row collar of the consecutive-prime difference triangle. This checks the terminal-change obstruction without evaluating its deep leading apex.

Every one of the **3,001,129** genuine prime endpoints from 13 through 50,000,000 coalesces with **all** single integer terminal replacements that preserve the mod-3 moving diagonal through its coalescence depth. The maximum depth is **165** (attained twice; first at the consecutive pair 17,051,707→17,051,887). There are no failures within the tested 192-row collar. Through 10,000,000, the maximum is 128, first at 3,826,157. The earlier range through 139,999 reproduces depth 61 and its endpoint 40,693. Once two moving diagonals coincide as integers, every later entry agrees regardless of what mode of comparison follows. **This verifies invariance under one substituted terminal; it does not compute or prove that the true apex equals 1 at these larger endpoints.**

Fix the genuine penultimate prime p and true gap g. At row 1 the allowed absolute values are exactly all nonnegative integers congruent to g mod 3: the positive side x=p+z realizes every one of them with the required terminal residue, so allowing both sides cannot enlarge the set. At each later driver c, clip the progression to the two sides of c and retain the sides satisfying the prescribed output residue. A surviving side maps to a whole progression of stride 3. If both signs survive, the residue of the signed difference is zero; when both sides have points they share the same minimum reflected value zero. Hence the union is still one progression, and the two endpoints are exact even when the upper one is unbounded.

The first D cells of the new right diagonal depend only on the first D cells of the old right diagonal and the new prime, so two arrays suffice. After the sieve, the replay uses O(D·π(B)) operations and O(D) incremental state. It does not build the full difference triangle. Counting a singleton at exactly row j means the first j mod-3 difference cells suffice at that endpoint.

```js

function scan(B, D) {
 const is=new Uint8Array(B+1).fill(1);is[0]=0;is[1]=0;
 for(let p=2;p*p<=B;p++)if(is[p])for(let j=p*p;j<=B;j+=p)is[j]=0;
 let d=new Int32Array(D+1),row=d.slice();d[0]=2;
 const mod=a=>(a%3+3)%3;
 let n=0, count=0, max=[0],firstFail=null, fail=0,byPrefix=null, hist=Array(D+1).fill(0);
 for(let q=3;q<=B;q++)if(is[q]){
  n++;
  const v0=d[0], g=q-v0;
  row[0]=q;row[1]=g;
  let l=mod(g),h=Infinity,seen=0;
  const end=Math.min(n,D);
  for(let j=1;j<end;j++){
   const a=d[j],b=row[j+1]=Math.abs(row[j]-a);
   if(q<=11||seen)continue;
   const pos=mod(l-a-b)===0,neg=mod(a-l-b)===0;
   let lo=Infinity,hi=-Infinity;
   if(pos){const x=Math.max(l,a+mod(l-a));if(x<=h){lo=x-a;hi=h-a;}}
   if(neg){const x=Math.min(h,a-mod(a-l));if(x>=l){lo=Math.min(lo,a-x);hi=Math.max(hi,a-l);}}
   if(lo>hi)throw Error("lost true cell");
   l=lo;h=hi;
   if(l===h){if(l!==b)throw Error("wrong cell");seen=j+1;}
  }
  if(q>=13){count++;if(seen){hist[seen]++;if(seen>max[0])max=[seen,v0,q];}else {fail++;if(firstFail===null)firstFail=[q,n,l,h];}}
  if(q===139999)byPrefix=[count,max.slice(),fail];
  [d,row]=[row,d];
 }
 return {B,D,count,max,fail,firstFail,byPrefix, tail:hist.map((c,i)=>[i,c]).filter(([i,c])=>i>=50&&c)};
}

const r=scan(50000000,192);
if(r.count!==3001129||r.fail!==0||String(r.max)!=="165,17051707,17051887")
 throw Error("coalescence census");
console.log(r);
```

## At 17,051,887 the depth 165 is independent of precision

At this endpoint every comparison on the changed diagonal through row 164 is a positive subtraction or a tie. For **any** finite modulus M, an arbitrarily large replacement congruent to the true last label modulo M then stays on the positive branch and matches all 164 residue cells. At row 165 the true comparison is 0 against 2. For any modulus M≥3 other than 4, positive subtraction cannot yield the right output residue: −2 and +2 are distinct modulo M. A compatible input therefore lies in [0,2] on the negative branch and is 0 modulo M, so it is exactly 0. Thus no finer fixed modulus improves on depth 165 at this endpoint if only residue reads are used. This extends the earlier [precision-independent 61-row fence](https://github.com/eliottcassidy2000/abstract-structures/blob/9927d1a853177cb3afd25226072066eeebd22100/abstract-concepts/gilbreath-precision-independent-leading-diagonal-61-row-fence.md).

To replay the named comparison, replace the final return in scan by `return {d:[...d], row:[...row]}`, call `scan(17051887,165)`, and inspect indices i=0,…,164 using row-zero indexing: the final output state has the true new diagonal in `d` and the preceding one in `row`, so the signed input difference at gate i is exactly `d[i]-row[i]`. The first strict negative is i=164, with entries 0 and 2.
