# Two wrong bits: seven XOR checks with balance, eight without

The [one-error Petersen observer](./project-zeros-petersen-physical-and-xor-fault-checks.md) has sharp XOR budgets 3 and 4. For **two** adversarial bit errors anywhere in the combined physical/check word, the corresponding sharp budgets are **7 and 8**. The six physical bits here include the appended balance column; the punctured version has just the original five bits.

In the full case the differences of the ten actual rows comprise every nonzero even vector of length six except the all-ones vector. In the punctured case they comprise every nonzero five-bit vector except the all-ones vector. Both exceptions already weigh at least five and impose no condition. Thus the full problem is to extend the even subspace of F₂⁶ by a linear map with combined distance five; the punctured problem is to make a systematic binary linear code of dimension five with distance five.

Write v_i for the binary column specifying which extra XORs read coordinate i. For each named difference d the requirement is wt(XOR_(i∈d) v_i)≥5−wt(d). Explicit successful columns, written as binary integers, are (0,7,56,73,82,100) with seven check bits, and (15,240,51,92,197) with eight. Exhaustive lower bounds at six and seven check bits respectively are below. Smaller budgets cannot work if those fail, since one could append zero checks. In the full case translating all columns by v_0 does not change any even difference, so fix v_0=0. In both cases permuting check coordinates preserves all Hamming weights. Once j columns are placed, partition the check coordinates by their common j-bit prefix. From each class choose only the number of ones in the next column: all arrangements at that count are related by a permutation fixing the old columns. This tests every possible assignment without omitting any physically distinct constraint.

```js
function search(n,r){
 const N=1<<n,limit=1<<r,w=Uint8Array.from({length:limit},(_,i)=>i.toString(2).replaceAll("0","").length),a=[],val=new Uint16Array(N);
 const constraint=d=> n===5||!(d.toString(2).replaceAll("0","").length&1);
 function rec(j){
  if(j===n)return a.slice();
  const blocks=new Map();
  for(let i=0;i<r;i++){let k=a.reduce((z,x,b)=>z|((x>>i&1)<<b),0);blocks.set(k,(blocks.get(k)||[]).concat(i));}
  const B=[...blocks.values()];
  function test(v){
   if(n===6&&j===0&&v)return null;
   for(let d=0;d<(1<<j);d++){
    const z=d+(1<<j),u=c[z],y=v^val[d];
    if(u>0&&w[y]<u)return null;val[z]=y;
   }
   a.push(v);const ret=rec(j+1);a.pop();return ret;
  }
  function pick(i,v){if(i===B.length)return test(v);let z=0;for(let j=0;j<=B[i].length;j++){const x=pick(i+1,v|z);if(x)return x;if(j<B[i].length)z|=1<<B[i][j];}return null;}
  return pick(0,0);
 }
 const c=Array.from({length:N},(_,d)=>constraint(d)?5-d.toString(2).replaceAll("0","").length:0);
 return rec(0);
}
function differences(p) {
 const U=[],n=p?5:6;
 for(let i=0;i<5;i++){const t=(1<<i)|(1<<((i+1)%5));U.push(t|(p?0:32), t|(1<<((i+3)%5)));}
 return new Set(U.flatMap((x,i)=>U.slice(i+1).map(y=>x^y)));
}
for(const n of [5,6]){const D=differences(n===5);
 for(let d=1;d<1<<n;d++){
   const w=d.toString(2).replaceAll("0","").length;
   if(w<5&&(n===5||!(w&1))&&!D.has(d))throw Error("missing difference");
 }
 const r=n===5?8:7;
 if(search(n,r-1)||!search(n,r))throw Error("minimum");
}
```

This prices two-error XOR correction for the named Petersen rows. It does not give the optimum for arbitrary nonlinear Boolean check functions.
