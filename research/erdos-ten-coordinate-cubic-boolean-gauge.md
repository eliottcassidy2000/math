# A cubic Boolean gauge on the ten-coordinate slab

[Hardy's Pascal ceiling](https://github.com/eliottcassidy2000/math/blob/b3d11d2e464e0a9b596eacc366f26a9018e15f91/research/hardy-odd-hypersimplex-boolean-gauge-pascal-ceiling.md) leaves only the linear and cubic layers at half-weight five. Here is a cubic witness for both the intersection-parity and geometric majority sign matrices.

Write x_i=+1 on a five-subset of ten labels and -1 off it. For a bitmask b on the first six labels let x_b denote the corresponding monomial. Put 4F = sum of x_b for b in B plus 3 x_28 plus 2 x_35, where B is defined in the replay. The six-bit restrictions have weights 1 through 5. The two *excluded* constant patterns give F=-5,+5; all feasible patterns give F in {−1,+1}. The formula is odd. Thus Boolean extension to the full six-cube is not a valid prerequisite in this search.

The 126 representative triples are replaced here by five-subsets containing the first label. On these representatives the sign vector F is orthogonal to every coordinate sign vector. Its degree-three formula puts it in the sum of the linear and cubic layers, so it is purely cubic. The parity kernel gives switched row sum +9 and the majority kernel gives −7; the replay checks each coordinate and verifies the Boolean condition. See [Shannon's parity eigenspace formula](https://github.com/eliottcassidy2000/math/blob/3eb1770048a2d7a1d53e84016d922e8575a/research/shannon-odd-hypersimplex-gauge-coordinate-eigenspace-rigidity.md). This is not an optimal switch, or a global sign-reversal automorphism. The witness does not carry unchanged to half-weight 17, where the two excluded patterns become feasible.

```js
const B=[1,2,4,7,8,11,16,21,26,32,38,41,44,49,50];
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const mon=(b,x)=>(pop(b&~x)&1)?-1:1;
const F=x=>(B.reduce((s,b)=>s+mon(b,x),0)+3*mon(28,x)+2*mon(35,x))/4;
const X=Array.from({length:1024},(_,x)=>x).filter(x=>x&1&&pop(x)===5);
if(X.length!==126)throw Error("representatives");
for(const x of X){
 if(Math.abs(F(x))!==1||F(x^1023)!==-F(x))throw Error("not odd Boolean");
 let a=0,b=0;
 for(const y of X)if(y!==x){
  const t=pop(x&y);
  a+=(-1)**t*F(y);
  b+=Math.sign(2*t-5)*F(y);
 }
 if(a!==9*F(x)||b!==-7*F(x))throw Error("row sum");
}
for(let i=0;i<10;i++)
 if(X.reduce((s,x)=>s+F(x)*mon(1<<i,x),0)!==0)throw Error("linear part");
```
