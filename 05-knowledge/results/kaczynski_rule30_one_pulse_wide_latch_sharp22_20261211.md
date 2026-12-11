# One pulse latches Rule 30 at time 22 on wide strips

2026-12-11. [Shannon's two-pulse crop](shannon_rule30_zero_boundary_two_pulse_latch_20261211.md) is optimal at tick 14 when cost is time alone. If the cost is **the number of left-boundary inputs equal to 1**, wider crops permit a different optimum: one pulse, with the first three cells permanently 101 by tick 22. Euler's fixed-right light-cone witness method certifies the same optimum at width at least 25 with either fixed boundary or any time-varying right boundary.

* At width 8, take ten zeros, a 1, then eleven zeros. At width 9 another winning word is eight zeros, a 1, then thirteen zeros. Each works at every greater width.
* At widths 6 and 7 against arbitrary right inputs, one pulse can never win. Thus width 8 is the exact first adversarial crop that permits a single pulse.
* Time 22 is optimal for one pulse at every width at least 25, even with fixed right bit. Of words of length 22 and weight at most one, exactly those two win. As the crop upper certificate is adversarial, the same lower bounds hold for adversarial widths 8 to 24 too: a shorter winning word at smaller width against arbitrary right inputs would also win at width 25.

The crop upper bounds propagate sets of possible rows, whereas a failure on wide strips needs only one initial row. The width-25 bank below proves that no word of weight at most one wins at time 21 and that every other word fails at time 22. A win at an earlier instant would persist after trailing zeros, so testing time 21 suffices. At time t the first three cells see at most t+3 initial cells, and no right boundary at width at least t+3. Consequently the exact same bank works independently of the boundary and the appended initial row.

The following self-contained replay uses leftmost bit least significant. A 101 prefix is stable under left zero independently of its right neighbor.

```js
const bank=[24996040,33415036,1998848,8900552,0,33554431,26809943,24096474,22693495,2586331,31165410,13225431,10363530,18928368,11038908,7115337,23887816,2789961];
function step(w,s,L){
  return (((s<<1)|L)^(s|(s>>>1)))&((1<<w)-1);
}
function hit(s,w,t,j){
  for(let i=0;i<t;i++)s=step(w,s,+(i===j));
  return (s&7)===5;
}
for(const t of [21,22])for(let j=-1;j<t;j++){
  if(t===22&&(j===8||j===10))continue;
  if(bank.every(s=>hit(s,25,t,j)))throw Error("uncertified word "+t+","+j);
}
function full(w){return Array.from({length:1<<w},(_,x)=>x);}
function next(w,S,L){
  const A=new Set(),H=1<<(w-1);
  for(const x of S){const y=step(w,x,L);A.add(y);if(!(x&H))A.add(y^H);}
  return [...A].sort((a,b)=>a-b);
}
const good=S=>S.every(x=>(x&7)===5);
for(const [w,j] of [[8,10],[9,8]]){
  let S=full(w);
  for(let i=0;i<22;i++)S=next(w,S,+(j===i));
  if(!good(S))throw Error("latch");
}
for(const [w,count] of [[6,49],[7,51]]){
  const pending=[[full(w),0]],seen=new Set(["0:"+full(w)]);
  for(let i=0;i<pending.length;i++){
    const [S,p]=pending[i];
    if(good(S))throw Error("unexpected latch");
    for(let L=0;L<=1-p;L++){
      const T=next(w,S,L),k=(p+L)+":"+T;
      if(!seen.has(k)){seen.add(k);pending.push([T,p+L]);}
    }
  }
  if(pending.length!==count)throw Error("small crop census");
}
```

This identifies the other endpoint of the time-versus-control trade: one left intervention at tick 22 versus two at tick 14, with both optima valid uniformly on actual long strips. It does not require control of the initial row.
