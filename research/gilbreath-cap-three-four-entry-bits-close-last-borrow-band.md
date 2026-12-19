# Four entry bits certify the last cap-three Gilbreath borrow band

2026-12-19. In the [antipodal borrow census](https://github.com/eliottcassidy2000/abstract-structures/blob/f2f6ab8518ba196157975b4d217138161c1d6a54/abstract-concepts/gilbreath-colored-high-bit-rule90-antipodal-borrows.md), each of the nine late wall cells in the measured M=2 band sees an unresolved borrow if the borrows are treated as independent. They are not independent: the true absolute-difference map couples them through the same ten entry values. For this band **four high bits of the entry row suffice and are independently necessary**, with no readings of interior high bits or interior borrows.

The example uses the first 8,192 consecutive-prime half-gaps. At row 55 the measured global cap is 3, and the wall at relative depths 1 through 9 depends only on the first ten entries. Their parity tape is (1,0,1,0,1,0,1,0,0,1), and their true high bits are all zero. Supply the parity tape and the cap, and separately read the high bits at zero-based positions 0,2,4,6. All 64 completions of the other six bits give values at most one on all nine specified wall cells. In contrast, 804 of the 1,024 completions without the four readings fail at least one wall cell. Flipping each of positions 0,2,4,6 individually, keeping all other bits at their actual zero values, gives an explicit failure. Consequently no fixed or adaptive physical-query scheme certifying this particular all-zero transcript can omit one of those four bits under this model.

The finite replay uses literal integer differences and independently checks every minimal entry certificate, also separating the nine individual depth tests. It neither deduces the entry cap from prime structure nor extends to longer walls by itself. The next comparison is between a prime-specific certificate for those four entry values and the cost of certifying all interior borrow bits.

```js
(() => {
const K=8192,L=85000,sv=new Uint8Array(L),p=[];
for(let n=2;n<L&&p.length<K+2;n++)if(!sv[n]){p.push(n);for(let m=n*n;m<L;m+=n)sv[m]=1;}
const a=Int16Array.from({length:K},(_,i)=>(p[i+2]-p[i+1])/2);
for(let t=0;t<55;t++)for(let i=0;i<K-t-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
const z=Array.from(a.slice(0,10)),lo=z.reduce((m,x,i)=>m|((x&1)<<i),0), H=z.reduce((m,x,i)=>m|((x>>1)<<i),0);
if(Math.max(...a.slice(0,K-55))!==3)throw Error("wrong cap");
const bad=[], sig=[];
for(let m=0;m<1024;m++){
 const q=z.map((x,i)=>(x&1)|(((m>>i)&1)<<1));let hit=0;
 for(let d=1;d<=9;d++){for(let i=0;i<10-d;i++)q[i]=Math.abs(q[i]-q[i+1]);if(q[0]>=2)hit|=1<<(d-1);}
 sig.push(hit);if(hit)bad.push(m^H);
}
function minimal(E){
 const G=[];for(let m=0;m<1024;m++)if(E.every(e=>m&e)&&!G.some(x=>(m&x)===x))G.push(m);
 return G.map(m=>Array.from({length:10},(_,i)=>i).filter(i=>(m>>i)&1));
}
const expected=[[[0]],[[0,2]],[[0,2]],[[0,2,4],[0,1,3,4]],[[0,4]],[[0,2,4,6]],[[0,2,4,6]],[[0],[2],[4],[6]],[[2],[4],[6],[0,9]]];
const depth=Array.from({length:9},(_,k)=>minimal(sig.flatMap((x,i)=>(x>>k)&1?[i^H]:[])));
if(p.at(-1)!==84053||lo!==597||H!==0||bad.length!==804||
 JSON.stringify(minimal(bad))!=="[[0,2,4,6]]"||JSON.stringify(depth)!==JSON.stringify(expected)||
 [0,2,4,6].some(i=>!sig[1<<i]))throw Error("entry certificate replay");
})();
```
