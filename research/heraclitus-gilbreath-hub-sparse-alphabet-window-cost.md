# The cap-291 hub charges extra return types for passing short windows

A short window with its own depth-specific wheel bank need not pass merely because a long tape passes. Combining [Cauchy's crossing-window deck](https://github.com/eliottcassidy2000/math/blob/e1407e5e366e0498ee1063a3607620436a87554b/research/cauchy-gilbreath-eight-return-joint-window-exclusion.md) with the [minimum-alphabet test](https://github.com/eliottcassidy2000/math/blob/44ff5d50d66f78de902eac745f1b1774a14c53e6/research/heraclitus-gilbreath-hub-minimum-alphabet-and-period.md) gives an exact cost in physical return types. In an eight-return survivor the cost is different at the two feasible starts of a four-window. Positions in both tables start from zero.

| Short length | Start slot | Minimum distinct types on the whole eight-tape | Witness |
|---:|---:|---:|:---|
|4|1|4|50,3,82,24,50,82,3,24|
|4|2|3|64,64,36,36,32,64,36,64|
|5|1|4|38,101,54,101,54,22,38,101|
|5|2|4|62,10,85,0,62,85,10,62|

There is also a simple sparse-alphabet deck. None of the nine two-type eight-tapes, the unique two-type nine-tape, or the six two-type thirteen-tapes has any proper passing window. At depth ten there are exactly 25 three-type survivors: 23 with no proper passing window, one with a passing three-window at slot 4 only, and one with passing three-windows at both slots 2 and 4. Thus the two named windows of the same length can coexist at length three even in a minimum-alphabet tape; statements about four- or five-window uniqueness do not extend to length three.

The empty depths 1, 6, 7, 11 and 12 in the relevant range come from the [independent depth census](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md). Every other shorter depth was checked at every physical slot. This is a finite wheel result, not an actual run of consecutive primes.

## Exact replay

Use the offset array O in [the original five-block ordering](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). A named shorter window restores only primes absent from the long bank. For the same prime already in the long bank a witness phase shifts with the start of the window and is automatically a legal witness there. Distinct restored copies may use different phases; their physical word slots cannot differ. The slot search never branches on phases, so it counts each ordered word once.

```js
const bank=(O,m)=>{
let P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
return P.filter(p=>p>13).flatMap(p=>{
const R=Array.from({length:p},()=>[]);for(let i=0;i<108;i++){const bad=new Uint8Array(p);for(const o of O[i])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(i);}
const L=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(X=>X.every(q=>q.length));
let n=L.reduce((s,R)=>s+R.reduce((s,L)=>s*L.length,1),0);if(!n)return [];
const bit=Array.from({length:m},(_,j)=>Array(108).fill(0n));
for(let k=0;k<L.length;k++){let v=1n<<BigInt(k);for(let j=0;j<m;j++)for(let i of L[k][j])bit[j][i]|=v;}
return [{p,L,n,bit}];
}).sort((a,b)=>a.n-b.n||a.p-b.p)
};
const states=new Map([2,3,4,5,8,9,10,13].map(k=>[k,bank(O,k)]));
const ids=Array.from({length:108},(_,i)=>i);
const whole=(m,w)=>states.get(m).every(a=>w.reduce((v,i,j)=>v&a.bit[j][i],-1n));
undefined
const rows=[
 [4,1,4,[50,3,82,24,50,82,3,24]],
 [4,2,3,[64,64,36,36,32,64,36,64]],
 [5,1,4,[38,101,54,101,54,22,38,101]],
 [5,2,4,[62,10,85,0,62,85,10,62]]
];
for(const [k,j,c,w] of rows){
 if(run(8,c-1,[[k,j]],true).n||new Set(w).size!==c||
 !whole(8,w)||!whole(k,w.slice(j,j+k)))throw Error("window cost");
}
for(const [m,cap,n] of [[8,2,9],[9,2,1],[10,3,25],[13,2,6]]){
 const z=run(m,cap,[],false), D=new Map;
 if(z.n!==n)throw Error("sparse size");
 for(const w of z.out){
  const t=[];for(const k of states.keys())if(k<m)
   for(let j=0;j+k<=m;j++)if(whole(k,w.slice(j,j+k)))t.push([k,j]);
  const s=JSON.stringify(t);D.set(s,(D.get(s)??0)+1);
 }
 if(m!==10&&(D.size!==1||D.get("[]")!==n))throw Error("empty proper deck");
 if(m===10&&(D.size!==3||D.get("[]")!==23||D.get("[[3,4]]")!==1||
 D.get("[[3,2],[3,4]]")!==1))throw Error("short deck");
}
```
