# Sharp cap-six height-four cutoff: depth 28

For any increasing odd tape above 17 avoiding the primes through 17, if all its half-gaps are at most six, every apex at depth **28** or later is at most **3**. Depth 27 still admits a fully residue-admissible word of apex 4. This improves the [depth-55 parity-only cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797062131394329) by checking literal eight-gap integer windows, following [Ramanujan's shallow height-three gate](https://github.com/eliottcassidy2000/math/commit/daec534cd1bbd1b1af59ee68a36605e0fac46777). It does not rule out a late 3. Depth is counted from the half-gap row.

## Proof

For a row in [0,M], an apex of M forces the whole ancestor row to be in {0,M}. Indeed a row mixing an interior with a boundary entry has an adjacent mixed pair and hence an interior entry in the next row. An all-interior row loses the maximum outright. Iterate, or use maximum parentage in [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712). On an ancestor row in {0,M}, dividing by M gives the exact binary Pascal read.

Subtract 1 from all raw half-gaps to put them in [0,5]; from the first difference onward this changes nothing. A depth-seven apex of 5 would require all eight raw gaps in {1,6}. Modulo 3 the tape can use at most one gap 1 because gap 6 fixes the residue and two +1 moves hit the excluded residue. Modulo 5 each run of gap 6 has length at most 3, because it adds 1 to the half-coordinate. Two such runs and one gap 1 give at most seven gaps, contradiction. Thus row seven is capped at 4.

A prospective depth-28 apex of 4 needs 29 raw gaps and all 22 overlapping eight-gap windows in its cone to have apex 0 or 4. Work on the wheel through 13, using coordinates x with forbidden residue 0 at each odd prime (translate (p-1)/2 by the inverse of 2 on the wheel). From x take every legal jump of size 1 to 6. Retain the last seven jumps as a base-six state; the eighth supplies a precomputed literal apex. Keep the word only if the new shallow apex is 0 or 4. At the target length, its divided row-seven bit word has final XOR at the submask positions of 21 (positions 0,1,4,5,16,17,20,21). The exact replay below counts:

- 28 gaps: 10 wheel-start/word pairs with apex 4, all still admissible after the modulus-17 check.
- 29 gaps: precisely 2 wheel-start/word pairs with apex 4; both cover every residue modulo 17.

So depth 28 has no 4, and the maximum remains at most 3 all the way down. There is no need to certify that wheel survivors are consecutive: all legal jumps, including skips, were allowed, which is stronger.

The 28-gap word `1654543212343216545612345454` has row seven `400000004040444404040`, apex 4, and ordinary span 200. Its partial sums omit a residue for every prime through 29 (the ordinary-coordinate offsets are twice the partial sums, and parity is automatic). No larger prime can be covered with 29 positions. Thus depth 27 is genuinely sharp for full residue admissibility. As for the cap-five witnesses, realizing it as a consecutive-prime block arbitrarily far out would follow from Dickson plus CRT for the omitted offsets; it is not an observed prime block here.

This moves the marked cut for the remaining height-three problem: from depth 28 onward, **every** 3-apex cone must have its entire row-28 ancestor in {0,3}. Row seven need no longer be assumed free of 4s. The exact wheel automaton is a product of a residue vertex with a seven-letter comparison memory; the final binary read is independent of the modulus used to filter the surviving paths.

## Exact replay

```js
const P=[3,5,7,11,13], W=15015, Q=6**7;
const allowed=Uint8Array.from({length:W},(_,i)=>+P.every(p=>i%p));
const out=Array.from({length:W},(_,i)=>allowed[i]?[1,2,3,4,5,6].filter(d=>allowed[(i+d)%W]):[]);
const cache=new Int8Array(6**8).fill(-1), row=new Int8Array(8);
function local(w){
  if(cache[w]>=0)return cache[w];
  for(let i=0;i<8;i++,w=(w/6)|0)row[i]=w%6+1;
  for(let n=7;n;n--)for(let i=0;i<n;i++)row[i]=Math.abs(row[i]-row[i+1]);
  return row[0];
}
const gaps=new Uint8Array(29), bit=new Uint8Array(22);
const count={28:[0,0],29:[0,0]};
function scan(x,w,n){
  if(n>=28){
    const k=n-8;let j=k,b=0;
    do{b^=bit[j];if(!j)break;j=(j-1)&k;}while(true);
    if(b){
      count[n][0]++;
      let s=0,m=1;
      for(let i=0;i<n;i++){s=(s+gaps[i])%17;m|=1<<s;}
      if(m!==131071)count[n][1]++;
    }
  }
  if(n===29)return;
  for(const d of out[x]){
    const a=w*6+d-1;
    let v=n<7?0:cache[a];
    if(v<0)v=cache[a]=local(a);
    if(v!==0&&v!==4)continue;
    if(n>=7)bit[n-7]=v/4;
    gaps[n]=d;
    scan((x+d)%W,a%Q,n+1);
  }
}
for(let x=0;x<W;x++)if(allowed[x])scan(x,0,0);
if(count[28].join()!=="10,10"||count[29].join()!=="2,0")throw Error(JSON.stringify(count));
const witness=[..."1654543212343216545612345454"].map(Number),points=[0];
for(const d of witness)points.push(points.at(-1)+d);
for(const p of [...P,17,19,23,29])
  if(new Set(points.map(x=>x%p)).size===p)throw Error("residue witness");
let a=witness;while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
if(a[0]!==4)throw Error("apex witness");
console.log(count);
```
