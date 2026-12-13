# Dense A203069 clock slope is at most 21/65

Improve the [39-window bound 64/195](https://github.com/eliottcassidy2000/math/commit/0821aadf6a945100071d06f5db5a85725b71ddca) to 21/65 for every cyclic clock of length N≥39. The lower slope 5/18 is unchanged.

A legal window word has every selected translate private within the line window, and covers its positions 21,…,38. The source enumerates all 1748 legal words of weight 13, and rules out all larger weights. Start at any weight-13 word. Explore one-step shifts, retaining just legal words of weight 12 or 13. There are no walks of ten windows starting at a weight-13 word. Every shorter such walk has at most four weight-13 windows. Thus any maximal run of weights at least 12 contributes at most four weight-13 windows: start reading that run at its first 13. If the entire clock is such a run and contains a 13, repeat the cyclic word to contradict the ten-window test.

Write h for the number of 13-windows and d for the number of windows at most 11. Then h≤4d and h≤N−d. The total window weight is at most 12N+h−d≤(63/5)N, by maximizing at d=N/5. Each start is counted 39 times, proving |K|≤floor(21N/65). In particular this distinguishes mere absence of five consecutive saturated windows from forced loss *below* the neutral weight before the next cluster of saturated windows.

## Replay after the source's 1748-word enumeration

```js
function legal(w) {
  const count=new Uint8Array(60), starts=[];
  for(let i=0;i<39;i++)if(Math.floor(w/2**i)%2){
    starts.push(i); for(const d of s)count[i+d]++;
  }
  for(let i=21;i<39;i++)if(!count[i])return false;
  return starts.every(i=>s.some(d=>count[i+d]===1));
}
const layers=Array(10).fill(0);
function check(w,weight,len,hi){
  if(len>=10||hi>4)throw Error("unexpected long or heavy run");
  layers[len]++;
  for(let b=0;b<2;b++){
    const v=Math.floor(w/2)+b*2**38, h=weight+b-w%2;
    if(h===13&&words.has(v)||h===12&&legal(v))
      check(v,h,len+1,hi+Number(h===13));
  }
}
for(const w of words)check(w,13,1,1);
console.log(layers);
```

This improves the extremal bound for modular cover obstructions, not actual prime-event frequencies.
