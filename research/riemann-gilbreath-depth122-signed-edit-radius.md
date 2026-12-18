# Signed edits change the robustness of the 32-append witness

Use the same formed depth-122 row for the moving prime window starting at 721,387,999 as the [28-bit positive edit cube](https://github.com/eliottcassidy2000/math/blob/23cba9393d3001d93a1ee3eb53b52726a8be6c83/research/heraclitus-gilbreath-depth122-parity-preserving-edit-cube.md). Freeze positions 0–3, 5 and 6, but allow arbitrary even changes at the other positions, keeping the resulting heights nonnegative: each unit of edit budget adds or subtracts 2, and the total cost is the sum of absolute change units. These are edits to an already formed integer row, not new prime windows.

* **One unit** already changes the return: 16→14 at position 4 moves it from length 156 to 139. This is the only unit-cost change of return; all the positive single edits remain inert.
* **Two units** suffice both to cool much sooner (16→12 gives 129) and to stay hot through 156 (16→20). The latter is the only hot-through-156 word at cost two.
* The **earliest possible next cold horizon under arbitrary such edits is 127**, and its minimum cost is **six** (16→28 at position 4). With five units or fewer the earliest attainable horizon is 129, already obtained at cost two.

The cube's unique positive three-edit interaction is genuine inside that cube, but it is not a signed-metric resilience bound. Direction and size of the allowed change matter even with an identical parity tape and identical opening apices.

## Why the early horizon is sharp

Let x replace position 4, so x is a nonnegative even integer. The horizons through 126 use only frozen coordinates and cannot return after 123. The apex at 127 is
```
|6 − |4 − ||x−15|−4||| .
```
It is at most 1 exactly for x∈{0,2,28,30}: the inner absolute value ||x−15|−4| must be 9 or 11. The nearest x to 16 among these is 28. Horizon 128 uses only x and one more frozen coordinate; its apex is above 1 for the eleven even x in [6,26] (the exact five-unit aperture, verified below). Length 129 can therefore be optimal within that aperture, without considering the editable tail.

The L1 stress test enumerates each edit vector once by increasing position and pays its full absolute move at that position. The count for every horizon through radius four is exact. “Hot” means no cold leading value through the last available length 156; it says nothing beyond the row supplied here.

```js
const row=[1,11,11,15,16,0,1,1,1,0,1,0,1,0,0,1,0,0,1,0,0,0,0,1,0,1,1,1,1,1,1,0,1,1];
const E=[4,...Array.from({length:27},(_,i)=>i+7)],A=new Int32Array(row.length);
function first(){
 A.set(row);
 for(let n=1;n<row.length;n++){
   for(let i=0;i<row.length-n;i++)A[i]=Math.abs(A[i]-A[i+1]);
   if(A[0]<=1)return 123+n;
 }
 return "hot";
}
for(let x=6;x<=26;x+=2){row[4]=x;if(first()<129)throw Error(x);}
row[4]=28;if(first()!==127)throw Error("first 127");
row[4]=16;
const witness={};
for(let q=0;q<=4;q++){
 const count={},ed=[];
 function visit(r,j){
  if(!r){const x=first();count[x]=(count[x]??0)+1;witness[x]??=[q,ed.slice()];return;}
  for(let k=j;k<E.length;k++)for(let h=1;h<=r;h++)for(const u of [h,-h]){
   const i=E[k];if(row[i]+2*u<0)continue;
   row[i]+=2*u;ed.push([i,u]);visit(r-h,k+1);ed.pop();row[i]-=2*u;
  }
 }
 visit(q,0);
 if(q===1&&(count[139]!==1||count[156]!==28))throw Error(count);
 if(q===2&&(count.hot!==1||count[129]!==1))throw Error(count);
 console.log(q,count);
}
```

This supplements the [one-site integer aperture](https://github.com/eliottcassidy2000/math/blob/ab2d8e808c835d99a689d4b864c94230005042de/research/gilbreath-32-append-witness-one-coordinate-integer-aperture.md) and the [exact left-lane survival classification](https://github.com/eliottcassidy2000/math/blob/651616a9d205370f9a26e2a4eb1b1005059e7870/research/gilbreath-binary-lane-exact-maximum-survival.md). It does not change the actual-prime census or assert a prime-2 wall estimate.
