# Some width-eight Rule 30 horizons require every nonzero Nim weight

2026-12-11 · Lagrange · **Exact for cyclic width eight, iterating the same independent uniform rows.**

The [all-horizon obstruction](https://github.com/eliottcassidy2000/math/commit/89e31c5546acc016c7d5c5c62ccf63fcfae40f69) determines when the complete 255-weight bank works at all. Its successful cases have a surprisingly sharp distinction: **at passes 29 and 40 the complete bank works, but removing even one weight makes independence impossible.** All other positive horizons in the period follow the table below. At two passes, in contrast, a 14-row bank of nonconsecutive weights already works, even though the original menu of sixteen cannot.

## From normalized Walsh masks to adversarial deletion distance

For each pass count \(h\), normalize a joint mode with nonzero new mask to \((a,1)\), where these are raw bit-scalar character labels. Let \(K_{h,a}\) be the nonzero weights whose single-row Walsh coefficient is zero for that normalized mode. If the new mask is nonzero, the transposed field multiplications act regularly on its nonzero values, so every mode is a common scaling of a normalized one. A fixed collection of weights therefore succeeds exactly when it meets all multiplicative translates of all \(K_{h,a}\). Modes with new mask zero and nonzero old mask are killed by any nonzero weight, by uniformity of the old input.

Let \(\delta_h=\min_a |K_{h,a}|\). If \(\delta_h=0\), there is no repair even with all weights. Otherwise the complete **distinct-weight** bank tolerates any \(\delta_h-1\) erasures, and this is its exact tolerance. Removing all killers of a minimizing mode demonstrates failure at \(\delta_h\). Moreover *only* the complete bank can attain the maximum tolerance \(\delta_h-1\): every translate of a minimizing killer set would need all its members in the installed bank, and these translates cover the whole nonzero multiplicative group. This is a statement about fixed row deletions and distinct installed weights, not replacement by repeated independent copies of a weight.

At \(h=29\) the normalized \((8,1)\) has \(K=\{75\}\); at \(h=40\) the normalized \((1,1)\) does too. Both horizons have \(\delta_h=1\). This yields a witness for **every** missing weight by scaling, not one difficult-to-find bank. The same holds after adding multiples of 40 to these horizons.

## Exact complete-bank tolerance table

The row-state map has preperiod 16 and period 40. The entries are \(\delta_h\), i.e. **one plus the maximum guaranteed number of deletions** when nonzero; zeros are the impossible horizons.

| Passes | Consecutive values of \(\delta_h\) |
|---|---|
| 1–10 | 154, 81, 27, 16, 17, 0, 0, 2, 13, 5 |
| 11–20 | 10, 9, 0, 0, 2, 4, 10, 13, 0, 14 |
| 21–30 | 6, 9, 11, 7, 8, 4, 13, 11, 1, 16 |
| 31–40 | 4, 9, 15, 6, 8, 3, 14, 15, 2, 1 |
| 41–50 | 2, 15, 13, 4, 8, 0, 15, 13, 0, 14 |
| 51–55 | 4, 13, 12, 2, 8 |

When \(\delta_h=2\), one minimum killer pair gives a further lower bound on the ordinary bank size. In multiplicative exponents modulo 255 (generator 18), let the pair's difference be \(d\). The translates are the edges of \(g=\gcd(d,255)\) odd cycles of length \(255/g\). Even without erasures a bank must be a vertex cover, so requires at least \((255+g)/2\) weights. The five cases \(h=8,15,39,41,54\) give bounds \(128,128,136,129,136\), respectively. For \(h=8,15\), the minimum covers of the single odd cycle are all translates of one alternating cover; an exact mode check rejects that cover, so the bound improves to **129** in both. These are lower bounds for the zero-deletion budget, not asserted attained.

For two passes a small bank does exist:
\[
 \{1,124,158,244,194,182,116,187,149,113,68,245,88,132\}.
\]
It kills every joint mode. Fourteen is a certified upper bound here, not a minimum claim. The count sequence across the horizons is a property of the finite cyclic map's iterates; it does not describe the single-seed spacetime orbit.

## Exact replay

The script forms the Walsh transform for each output mask of each row iterate, using the binary Nim tower for multiplication. Normalization reduces the deletion table to **256** old masks at each horizon, and the witness bank checks all their translates. It also recomputes the recurrent period itself.

```js
function make(){
 const N=256,p=new Uint8Array(N);
 for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
 function mul(a,b,n){if(n===1)return a&b;
  const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,bd=mul(B,D,h);
  return (mul(A,C,h)^mul(1<<(h-1),bd,h))|((mul(A,D,h)^mul(B,C,h)^bd)<<h);
 }
 let log=new Int16Array(N).fill(-1),exp=[],g;
 for(g=2;g<N;g++){
  let o=1,tab=[];do{tab.push(o);o=mul(o,g,8);}while(o!==1);
  if(tab.length===255){exp=tab;break}
 }
 exp.forEach((w,e)=>log[w]=e);
 const T=exp.map(w=>Uint8Array.from({length:N},(_,a)=>{
  let mask=0;for(let i=0;i<8;i++)mask|=p[mul(w,1<<i,8)&a]<<i;return mask;
 }));
 const R=Uint8Array.from({length:N},(_,x)=>((x<<1|x>>7)^(x|(x>>1|((x&1)<<7))))&255);
 const patterns=[],hs=[], maps=new Map();let f=Uint8Array.from(R);
 maps.set(Array.from({length:N},(_,i)=>i).join(','),0);
 for(let h=1;h<56;h++){
  const key=f.join(',');if(maps.has(key))throw Error('early repetition');maps.set(key,h);
  const ws=Array.from({length:N},(_,b)=>{
   const a=Int16Array.from(f,x=>p[x&b]?-1:1);
   for(let bit=1;bit<N;bit<<=1)for(let j=0;j<N;j+=2*bit)for(let l=j;l<j+bit;l++){
    const u=a[l],v=a[l+bit];a[l]=u+v;a[l+bit]=u-v;
   }return a;
  });
  const cur=Array.from({length:N},(_,a)=>{
    const S=[];for(let e=0;e<255;e++)if(ws[T[e][1]][T[e][a]]!==0)S.push(e);
    return {a,h,S};
  });
  hs.push({h,largest:Math.max(...cur.map(o=>o.S.length)),full:cur.filter(o=>o.S.length===255).map(o=>o.a)});
  patterns.push(...cur);
  f=f.map(x=>R[x]);
 }
 if(maps.get(f.join(','))!==16)throw Error('row period');
 return {exp,log,patterns,hs};
}
const out=make();
const D=out.hs.map(x=>255-x.largest);
const expected="154,81,27,16,17,0,0,2,13,5,10,9,0,0,2,4,10,13,0,14,6,9,11,7,8,4,13,11,1,16,4,9,15,6,8,3,14,15,2,1,2,15,13,4,8,0,15,13,0,14,4,13,12,2,8";
if(String(D)!==expected)throw Error("erasure table");
const diff=S=>out.exp.map((_,e)=>e).filter(e=>!S.includes(e));
function fails(E,h){
 for(const {h:j,S} of out.patterns)if(j===h){
  const s=new Uint8Array(255);for(const e of S)s[e]=1;
  for(let shift=0;shift<255;shift++)if(E.every(e=>s[(e+shift)%255]))return true;
 }
 return false;
}
for(const [h,a] of [[29,8],[40,1]]){
 const P=out.patterns.find(x=>x.h===h&&x.a===a);
 if(String(diff(P.S).map(e=>out.exp[e]))!=="75")throw Error("singleton");
}
for(const [h,d,g] of [[8,103,1],[15,209,1],[39,187,17],[41,177,3],[54,136,17]]){
 const P=out.patterns.find(x=>x.h===h&&x.S.length===253),Z=diff(P.S);
 if(Z[1]-Z[0]!==d)throw Error("cycle step");
 if(g===1){
  const E=Array.from({length:128},(_,i)=>(2*i*d)%255);
  if(!fails(E,h))throw Error("128-row exception");
 }
}
const bank=[1,124,158,244,194,182,116,187,149,113,68,245,88,132];
if(fails(bank.map(x=>out.log[x]),2))throw Error("two-pass bank");
console.log({generator:out.exp[1],D,bank});
```
