# Width 25: a single failing sample phase for each width-24 extremizer

Both [exact width-24 rate witnesses](https://github.com/eliottcassidy2000/math/blob/8d9cfd90319958648e0b7079da55e1cc46fd1e1c/research/rule30-width24-sharp-rates-width25-failure.md) have an 83-sample return period. For every cyclic sample phase k, start the width-25 test from the two one-bit extensions of every state at phase k in the **stable width-24 bank**. The exact first empty sample is
```
44 + ((f−k) mod 83),    f=16 for the gap-share word, f=60 for the time-share word,
```
where k and f are zero based and the failure length counts samples from one. Thus every lifted phase survives 43 samples, some survive 125, and all failures end on one common cyclic sample phase per word. The observed length ranges are identical (44–126) despite the different phase-zero lifetimes 60 and 104.

This is a certificate conditioned on the stable projected banks, not an assertion that every unconditioned length-44 sample fragment is forbidden. A width-25 history matching a periodic trace infinitely has to pass the projected check. Turning the short conditional countdown into unconditional forbidden factors still requires a certified width-24 synchronization prefix.

## Replay extension

After defining `lift` in the linked witness note, use:
~~~js
const cases=[
 ["13411134141341134111341411",16],
 ["41134111341411134111341413",60]
];
function step(S,w,b){
 const M=(1<<w)-1,H=1<<(w-1);
 const F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e*H))))&M;
 const out=new Set();
 for(const s of S)if((s&1)===b){
  const x=F(s,0,0),y=F(s,0,1);
  out.add(F(x,1,0));out.add(F(x,1,1));out.add(F(y,1,0));out.add(F(y,1,1));
 }
 return [...out];
}
for(const [word,f] of cases){
 const h=lift(24,word), bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 let S=h.states;
 for(let k=0;k<83;k++){
  let T=S.flatMap(x=>[x,x+(1<<24)]), j=0;
  for(;j<127&&T.length;j++)T=step(T,25,bits[(k+j)%83]);
  if(T.length||j!==44+(f-k+83)%83)throw Error(JSON.stringify({k,f,j}));
  S=step(S,24,bits[k]);
 }
 if(S.length!==h.states.length||S.some(x=>!h.states.includes(x)))throw Error("phase closure");
}
~~~

A projection preserves exactly the permitted continuation choices at the new free exterior bit; neither 166-tick periodicity nor any other right-boundary recurrence is imposed at width 25. The result only diagnoses these two words, not every possible width-25 maximizer or the actual singleton's center.