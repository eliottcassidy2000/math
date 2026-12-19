# One width-24 forbidden tape kills both known width-23 extremizers

In the conditional Rule 30 strip model of [Hadamard's width-23 product certificate](https://github.com/eliottcassidy2000/math/blob/3973aad06ae244c47a01ba42dcc0b6180cadc95e/research/hadamard-rule30-width23-product-with-all-width24-forbidden-rotations.md), neither displayed maximizing cycle lifts to width 24, *even with arbitrary time-varying exterior*. Both contain exactly the same forbidden suffix of 55 center-zero samples:
```
0001000010100001010001000010101010001000010100001010001
```
It is the sequence obtained by deleting the starting mark from the complete gap word `3414134111341413`. The preceding mark need not be assumed. With the starting phases in Hadamard's note, failure occurs at sample 56 for the gap-share word and at sample 62 for the elapsed-share word. The common suffix with its first sample deleted is feasible; so 55 is exact among suffixes ending at this failed sample for these two phases. This is not a global shortest forbidden-word claim.

Starting with every 24-bit strip state, keep only the states whose first bit matches the next required mark, then advance twice with center bits 0 and 1 and either exterior bit at each tick. This is an exact-image calculation by induction and uses no periodicity assumption on the exterior. The two width-23 witnesses exist by the cited product certificate. A single Aho–Corasick prefix can therefore screen the two exhibited extremizers in any rotation. It takes a new check of the tight recurrent graph to decide whether all other maximizers at the same ratios also disappear.

## Standalone JavaScript replay

```js
const w="0001000010100001010001000010101010001000010100001010001";
function scan(s) {
  const N=1<<24,M=N-1;
  const F=(x,c,e)=>(((x<<1)|c)^(x|((x>>1)|(e<<23))))&M;
  let states=Uint32Array.from({length:N},(_,i)=>i);
  const seen=new Uint8Array(N), next=new Uint32Array(N);
  for(let j=0;j<s.length;j++){
    let n=0,b=+s[j],tag=j+1;
    for(const x of states){
      if((x&1)!==b)continue;
      const y=F(x,0,0),z=F(x,0,1);
      for(const v of [F(y,1,0),F(y,1,1),F(z,1,0),F(z,1,1)]){
        if(seen[v]!==tag){seen[v]=tag;next[n++]=v}
      }
    }
    if(!n)return [j+1,0];
    states=next.slice(0,n);
  }
  return [s.length,states.length];
}
if(scan(w)[1]!==0 || scan(w.slice(1))[1]===0)throw Error("suffix");
for(const [gaps,t] of [["3414134111",56],["1113414134111341413411341113414111341134",62]]){
  const mask=[...gaps.repeat(6)].map(g=>"1"+"0".repeat(+g)).join("").slice(0,t);
  if(!mask.endsWith(w)||scan(mask)[0]!==t||scan(mask)[1]!==0)throw Error("critical word");
}
```
