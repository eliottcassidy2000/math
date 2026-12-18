# A common-phase repair square at depth 31

Extend [the exact depth-31 obstruction](https://github.com/eliottcassidy2000/math/blob/72fee85a388504c9ec21b7ce2a05ba7181e9fd0c/research/gilbreath-hub-minimum-dilation-through-42.md). Its three maximal surviving banks can be witnessed on one square by changing only block 5 at returns 7 and 8. Every other individually permissive prime can keep **one and the same phase across all four corners**.

Start with the 31 zero-based return labels

    0,27,27,12,3,3,24,36,80,27,5,0,26,0,0,1,72,6,3,10,26,25,0,0,2,32,72,72,0,0,14

At return 7 choose 24 or 26; at return 8 choose 36 or 37. Exact failed guards at the four corners:

| Return 7 | Return 8 | Failing guards |
|---:|---:|:---|
|24|36|853 and 911|
|24|37|853|
|26|36|911|
|26|37|1231|

The three single-omission languages have pairwise minimum digit distances 1 between either of the first two single omissions and the 1231 omission, and 2 between the 853 and 911 omissions. The latter requires both flips: passing 853 and 1231 forces phase 72 at 1231; passing 911 and 1231 forces phase 1044. The marked bits then disagree at block 5 of both returns 7 and 8. Other distances are at least one by disjointness, and the square attains all three bounds.

## Direct verification

Use `blocks` from the pinned [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) and `prepare` from the [through-30 replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md). The union check includes primes above a single tape's automatic cutoff up to the union's cutoff; a prime that permits a full phase box necessarily permits the union of all choices. All corners follow the same base wheel at the named hub.

```js
const O=blocks.reduce((A,B)=>A.flatMap(a=>B.map(b=>[...new Set([...a,...b])])),[[]]);
const W=[0,27,27,12,3,3,24,36,80,27,5,0,26,0,0,1,72,6,3,10,26,25,0,0,2,32,72,72,0,0,14], C=[853,911,1231], rows=[];
for(const a of [24,26])for(const b of [36,37]){
 W[6]=a;W[7]=b;rows.push([...new Set(W.flatMap((id,j)=>O[id].map(x=>x+60060*j)))]);
}
const U=[...new Set(rows.flat())],P=[];
for(let p=2;p<=U.length;p++)if(P.every(q=>p%q))P.push(p);
const bad=(o,p)=>new Set(o.map(x=>x%p)).size===p;
if(JSON.stringify(rows.map(w=>C.filter(p=>bad(w,p))))!=="[[853,911],[853],[911],[1231]]")
 throw Error("corner");
const tested=new Set(prepare(blocks,31).banks.map(([p])=>p));
for(const p of P.filter(p=>p>13&&!C.includes(p)))
 if((tested.has(p)||p>5581)&&bad(U,p))throw Error("common phase "+p);
```

This is a repair result in the endpoint wheel model, not an actual prime run.
