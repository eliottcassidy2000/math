# QR residual at 23 lanes: outside weight six forces 4 or 5 independent inside bits

Use the [canonical QR residual](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md) after pinning a weight-seven row R. The code upstairs is a linear lift of the QR residual into the seven inside bits modulo the span of the all-one vector (the choice of lift differs by R).

Consider any prospective named row whose outside word a has weight six. Every competing outside word x with |x outside a|=2 must acquire at least three more bits outside the named row on BOTH lifts (they differ by R). If the named row uses one inside bit i, its six free inside positions must split exactly 3–3. The parity of the six-bit read off i is therefore 1. This parity descends to a well-defined linear functional on the lift quotient since six is even. Thus each such x gives the equation `ell_i(x)=1` on the linear lift. If the row uses zero inside bits, the free seven must split 3–4; only the one-inside-bit branch uses the linear parity formula.

For the six weight-six outside pivot representatives, there are 6,6,8,6,6,8 tight competitors named by x (all have weight five). Their span ranks are **4,4,5,4,4,5**. The equations are consistent, and force `ell_i(a)=0` in every orbit. The same inside bit used on a second named row gives a shared functional, not a new independent variable.

```js
const p=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let X=[0];for(let j=0;j<9;j++)X.push(...X.map(x=>x^(313<<j)));
X=X.filter(x=>x<65536);
const actual=[];
for(const a of [843,1686,2289,4578,4777,6744]){
 const Q=X.filter(x=>x&&p(x&~a)===2);
 const E=new Set([0]);for(const x of Q)for(const y of [...E])E.add(y^(x|65536));
 if(Q.some(x=>p(x)!==5)||E.has(65536)||!E.has(a)||E.has(a|65536))throw Error("affine check");
 actual.push([Q.length,Math.log2(E.size)]);
}
if(JSON.stringify(actual)!=="[[6,4],[6,4],[8,5],[6,4],[6,4],[8,5]]")throw Error("counts");
```

The construction gives linear pruning before choosing the seven inside coordinates of each row. It does not exclude 23 lanes.
