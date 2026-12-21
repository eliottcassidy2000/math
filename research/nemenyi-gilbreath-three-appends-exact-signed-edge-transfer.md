# Three-appends certificate from exact right-edge transfer

The [right-edge correction](https://github.com/eliottcassidy2000/math/blob/25b6a19e09a9c16f9cef372c4eba8cf09fe0eb93/research/nemenyi-gilbreath-multistep-skip-matchings-and-cap-two-law.md) invalidates the unconditional skip-stride inequality on appended edges. Here is a replacement using the correct causal direction. Independently choosing the first two hypothetical half-gaps anywhere in **1,...,77**, the exact 209-driver truncation admits all third gaps from 1 through **120, 107, and 974** on the actual old prefixes ending at primes **11,116,307, 15,203,963, and 20,831,761**, respectively. The same boxes are safe on the full edges conditional on the [verified binary tail of the two-million panel](https://github.com/eliottcassidy2000/math/blob/d4d28d7b4b3b328816e42438ae7f6c488216d8f5/research/weil-gilbreath-two-million-right-edges-sharp-161-170.md). The upper ends are exact for the truncated test, not upper bounds on the actual full-edge apertures.

## The missing signed turn

Write y for the edge after the first append and z after the second. At position i there are signs σ_i,τ_i in {−1,+1} such that
```
y_i = z_i + σ_i z_(i+1),      d_i = y_i + τ_i y_(i+1).
```
The plus cases correspond to crossing the old driver (zero can use either sign). Thus
```
d_i = z_i + (σ_i+τ_i) z_(i+1) + τ_i σ_(i+1) z_(i+2).
```
The skip upper bound survives whenever the two named signs are not both plus; otherwise a coefficient 2 on the middle site can be necessary. For example d_i=4 and entering gaps 2 and 1 give y=(2,2) and z=(1,1,1). It is the simultaneous turn, not a failure of Pascal parity, that obstructs cancellation. Modulo two the middle term always vanishes.

## Exact coupled transfer

For a window d_0,...,d_(w-1) and state (a,b)=(y_i,z_i), the next state is exactly
```
T_i(a,b) = (|a-d_i|, |b-a|).
```
It is deterministic and preserves a common bound G on the first two entering gaps and the old driver heights. Define the two-layer suffix mass by F_w(a,b)=b+|b−a| and F_i(a,b)=b+F_(i+1)(T_i(a,b)). A backwards pass costs O(wG²). Final reachability can use a boolean pair-state ledger. At any reachable state, the overload at that position is exactly b−1−F_(i+1)(T_i(a,b)); the two final positions are tested directly. This retains both fold signs implicitly and permits no independent choice of separate rails. Direct replay below instead evaluates only the 77² initial pairs in each fixture.

The largest first and second exit heights on all three windows are 1, and every second-layer edge has no overload (maximum overload expression zero). Its safe third-append interval is therefore [0,1+sum z], by pulling [0,1] backward through the absolute folds, adding one driver at a time. The reverse path never creates a gap if the next driver is at most one plus the already accumulated suffix. Conversely any entering height greater than 1+sum z finishes above one, simply by subtracting the successive driver magnitudes. Minimizing the sum exactly over the initial pairs gives 119, 106, and 973, hence the stated endpoints. Once an append is binary at the end of the window, it stays binary while folding past a binary old tail; applying this successively to all three appends transfers the box to the full edges. No statement about eventual prime recharge follows.

## Exact replay

```js
function edge(p,R){
 let first=Math.max(3,p-30000),mark=new Uint8Array(p-first+1);
 for(let j=2;j*j<=p;j++){
  let prime=true;for(let q=2;q*q<=j;q++)if(j%q===0){prime=false;break;}
  if(prime)for(let i=Math.max(j*j,Math.ceil(first/j)*j);i<=p;i+=j)mark[i-first]=1;
 }
 let P=[];
 for(let q=p;q>=first&&P.length<=R;q-=2)if(!mark[q-first])P.push(q);
 P.reverse();let a=P.slice(1).map((x,i)=>(x-P[i])/2),d=[];
 while(a.length){
  d.push(a.at(-1));
  for(let i=0;i<a.length-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
  a.pop();
 }
 return d;
}
function box(d,A,B){
 let mass=Infinity,firstExit=0,secondExit=0,overload=-Infinity;
 for(let x=1;x<=A;x++){
  const y=[x];for(const q of d)y.push(Math.abs(y.at(-1)-q));
  firstExit=Math.max(firstExit,y.at(-1));
  for(let b=1;b<=B;b++){
   const z=[b];for(const q of y)z.push(Math.abs(z.at(-1)-q));
   secondExit=Math.max(secondExit,z.at(-1));
   let total=0;
   for(let i=z.length-1;i>=0;i--){
    overload=Math.max(overload,z[i]-1-total);
    total+=z[i];
   }
   mass=Math.min(mass,total);
  }
 }
 return [mass,firstExit,secondExit,overload];
}
for(const [p,m] of [[11116307,119],[15203963,106],[20831761,973]])
 if(box(edge(p,209),77,77).join()!==[m,1,1,0].join())throw Error("rectangle");
```
