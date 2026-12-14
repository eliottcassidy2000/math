# Eight optimal supports and quartic necessity for a blind wrong bit

On [the depth-45, width-10, offset-1 trusted chart](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md) at 58 cap-14 mode-2 labels, exactly **eight** six-tap supports correct one unknown wrong bit with a fixed one-bit checksum. Its algebraic degree over F2 is **exactly four at minimum** on each of those supports. This is stronger than checking a single witness. For comparison, the displayed seven-tap whole-register witness on that same chart has exact degree three *on that support*. Known erasures, zero-filled erasures and adversarial errors have different polynomial equations, so these bounds do not conflict with quadratic named-erasure checks.

Write a prospective decoder as a squarefree polynomial. Each endpoint of a trusted collision pair must agree with every point in its own error ball, and the two centers must disagree. These are linear equations for monomial coefficients, even though the resulting checksum is nonlinear. Because the first two collision pairs have disjoint 12-bit difference supports, every six-tap witness must take three from each. Thus the following exact replay tests every tap-optimal layout, not merely an affine representative. The recovered degree-four polynomials are exact over the six named raw bits. This is a capped finite theorem, not a wall bound.

## Exact replay
In the [earlier certificate](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md), insert this after `A(Y.length===14)` and the definition of `C`. It uses the existing `test` signed graph function; no tables of shapes or witnesses are required.

```js
function ptest(X,T,r,kind,d){const w=T.length;const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};const J=Array.from({length:1<<w},(_,i)=>i).filter(i=>pop(i)<=d);
 const U=Array.from({length:1<<w},(_,i)=>i).filter(i=>kind==="bit"?pop(i)<=r:new Set(T.flatMap((p,t)=>i>>t&1?[p/3|0]:[])).size<=r);
 const Y=X.map(row=>T.reduce((a,p,i)=>a|(row[p]<<i),0));const vals=Array.from({length:1<<w},(_,v)=>J.reduce((a,m,i)=>a|((v&m)===m?1n<<BigInt(i):0n),0n));const B=[];
 function add(x,b){for(let k=J.length-1;k>=0;k--)if(x>>BigInt(k)&1n){if(B[k]){x^=B[k][0];b^=B[k][1];}else{B[k]=[x,b];return true;}}return b===0;}
 for(let a=0;a<Y.length;a++){if(!add(vals[Y[a]]^vals[Y[a^1]],1))return null;for(const u of U)if(!add(vals[Y[a]]^vals[Y[a]^u],0))return null;}
 let s=0n; for(let k=0;k<J.length;k++)if(B[k]){let b=B[k][1],x=B[k][0]&s;for(;x;x&=x-1n)b^=1;if(b)s|=1n<<BigInt(k);}return J.filter((m,i)=>s>>BigInt(i)&1n);
}
const rawTriples=L=>L.flatMap((a,i)=>L.slice(i+1).flatMap((b,j)=>L.slice(i+j+2).map(c=>[a,b,c])));
let feasible=0, trials=0;
for(const a of rawTriples(C[0]))for(const b of rawTriples(C[1])){
 const t=[...a,...b].sort((a,b)=>a-b); trials++;
 if(!test(Y,t,1,"bit"))continue;
 feasible++;
 A(!ptest(Y,t,1,"bit",3) && ptest(Y,t,1,"bit",4));
}
A(trials===48400&&feasible===8);
const gapT=[32,35,36,126,132,135,140];
A(!ptest(Y,gapT,1,"gap",2)&&ptest(Y,gapT,1,"gap",3));
```

Example: on taps `30,32,36,136,138,140` listed in low-to-high mask order, the quartic ANF has monomial masks `2,8,9,10,11,12,13,14,18,19,21,22,24,32,35,36,37,40,41,45,48,49,51,53`.
