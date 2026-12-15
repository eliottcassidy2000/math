# Raw half-gaps modulo four do not identify a penultimate-rail subtraction

The [first-charge screen](https://github.com/eliottcassidy2000/math/blob/545c225cf28ddb9aeebc42dd0b3c284e213acf92/research/ramanujan_gilbreath_penultimate_first_charge_gate_20261215.md) can exclude the rail using the two actual parent heights. The [diagonal mod-four test](https://github.com/eliottcassidy2000/math/blob/e42d03a77ba81edc083039be5d9142006ad8612b/research/gilbreath_first_penultimate_rail_charge_and_mod8_screen_20261215.md) instead reads a *folded* half-gap modulus on the named diagonal. Here is a counterexample to replacing that folded input by even the entire **raw** half-gap vector modulo four.

Take two gap tapes, both beginning with the initial full gap 1, then twice one of the respective half-gap vectors:
```
U = (1,2,4,8,16,32,64,128,256,512,1024,2043,4046)
V = (1,2,4,4,8,20,48,108,232,484, 992,2011,4014).
```
The labels start at 2,3; all later labels are odd, both tapes are strictly increasing, and the two full label lists agree modulo 8. The half-gap vectors agree entry for entry modulo 4. These are integer tapes, **not** prime tapes.

Both walls are ones throughout the finite triangles. In the [three-rail geometry](https://github.com/eliottcassidy2000/math/blob/89fe995b3b4acdfd7e367f444f37f2de4468a05a/research/gilbreath_three_rail_exact_prequadratic_screen.md) the same k=11, E=34, a=b=d=0, c=1 color has full-height right parent B=4006 on both tapes. Their respective left parents are 4086 and 4022. On U the first positive penultimate-rail subtraction occurs at column 3, and the normalized folded cell is 1. On V there is **no** positive penultimate subtraction, and its corresponding cell is 3. The raw mod-four transcripts, the color and the exact right height all agree. The actual diagonal read used by the mod-four test does not agree, and the left height is not pinned by this example. There is no contradiction with either existing test.

## Direct verification

Index the gap row by t=0 and the wall by column 0. Set X(t,j)=D^t(gaps)[j], D(x)_i=|x_(i+1)−x_i|. The B-cone penultimate rail ends at first-column leaf t=11; its column-j node is X(12−j,j). A positive subtraction is exactly X(t,j)<X(t,j−1) at that node: then the right inverse operand is positive and the minus is strict, whereas equality is an irrelevant zero-charge branch. The verification below also checks the color along t=0..12 in column 1.

```js
const U=[1,2,4,8,16,32,64,128,256,512,1024,2043,4046];
const V=[1,2,4,4,8,20,48,108,232,484,992,2011,4014];
for(let j=0;j<U.length;j++)if((U[j]-V[j])%4)throw Error("raw residues");
for(const g of [U,V]){
 let x=[1,...g.map(v=>2*v)],T=[x];
 while(x.length>1){x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));T.push(x);}
 if(T.some(x=>x[0]!==1))throw Error("wall");
 const holes=[];
 for(let i=0;i<=12;i++)if(!T[i][1])holes.push(i);
 if(holes.join()!=="11")throw Error("color");
 console.log([T[0][12],T[1][12]],T[9][3]/2,
  Array.from({length:10},(_,i)=>i+2).filter(j=>T[12-j][j]<T[12-j][j-1]));
}
```
This is why a necessary screen computable from raw prime residues is not automatically a sufficient sign test. Conversely the observed *exact* parent heights can still exclude the rail when the first-charge bound fails. Neither direction identifies the unknown prime-2 wall.
