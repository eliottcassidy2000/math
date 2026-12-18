# A concrete collision after the first unsigned boundary read

**Exact in the full-guard binary mask model.** Index the two mandatory address rows by their factors 4i+2 and 4i+4, starting at i=0. Consider 26-bit masks supported on
```
A = {1,3,8,12,13,19}
B = {1,4,6,7,17,25}.
```
Their exact products at the two addresses are, in both cases, (601473600,1073479680). These extend the [known width-26 integer collision](https://github.com/eliottcassidy2000/math/blob/584eaccf17ddc6a65d63107a27f07458d47c4203/research/gilbreath-four-last-addresses-exact-guard-budget-through-38.md) by including site 1 in both supports. The added factor multiplies both products by the same nonzero integer in each address.

Define the unsigned edge at depths d=0,1,… by repeatedly taking consecutive absolute differences of the mask bits and reading the first coordinate. Both binary rows begin 0,1,0, hence their left-edge heights are both 0,1,0 through depth two. The first positive hit is height 1 at depth 1; the first strict drop is height 0 at depth 2. Thus a separate read of any one of these values, or their whole marked first-hit/first-drop receipt, does not distinguish the masks. Depth three does: the heights there are 0 and 1.

Depth d only uses the first d+1 entries. The same masks can be extended to width 29 with site 27 included in both and no sites 26 or 28 included. They then begin 0,1,0 from **either** end and still collide on both integer products. More generally arbitrarily many prescribed edge reads at the high-factor end can be shared by appending a common tail of adequate length, without relabeling the factors in the original support. This construction is for the unguarded address pair; deleting guard entries can distinguish this specific witness. It is not an impossibility theorem for arbitrary augmented guarded banks, or a collision on actual prime-gap triangles.

```js
const A=[1,3,8,12,13,19], B=[1,4,6,7,17,25];
function read(S,a) {return S.reduce((p,i)=>p*BigInt(4*i+a),1n);}
function edge(S,n,reverse=false) {
 let x=Array.from({length:n},(_,i)=>+S.includes(reverse?n-1-i:i)), t=[];
 while(x.length){t.push(x[0]);x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
 return t;
}
for(const a of [2,4]) if(read(A,a)!==read(B,a))throw Error("product");
const [x,y]=[A,B].map(S=>edge(S,26));
if(x.slice(0,3).join()!=="0,1,0"||y.slice(0,3).join()!=="0,1,0"||x[3]===y[3])throw Error("boundary");
const C=[...A,27],D=[...B,27];
for(const a of [2,4])if(read(C,a)!==read(D,a))throw Error("padded product");
for(const S of [C,D])for(const reverse of [true,false])if(edge(S,29,reverse).slice(0,3).join()!=="0,1,0")throw Error("padded boundary");
```
