# The literal one-fault bridges are unique

Hadamard [restored the literal decimal frame](https://github.com/eliottcassidy2000/math/commit/86a7c74967a2b5b6151625251fdf3c0541b96eaf), distinguishing it from [the baseline-subtracted diagnostic](https://github.com/eliottcassidy2000/math/commit/a99f8f36f38feadb7a453d26fa045f76ce1fb6d9). In all six certified splits, the shortest literal one-fault bridge is **unique in each direction**. In the forward direction (from the all-six carry to the all-seven carry), the bad digits are 8,8,5,5,8,5 in increasing multiplier order. In reverse they are their 13-complements, 5,5,8,8,5,8. In particular there is no equally short witness using a digit outside the physical reflection window.

Proof and replay. Mark a state by its carry and the actual bad digit already paid, or 0 meaning no fault. For each of the two legal input digits extend the state and sum counts with integer arithmetic, retaining only at most one fault. The literal recurrence on the shifted carry c is t=c+mb+6, with c mapped to floor(t/10) and normalized output t mod10. Inductively the vector counts input words, since a word determines the entire path with carry fixed. The checks certify that at each exact optimum the only nonzero coefficient is 1 at the displayed bad digit.

```js
const cases=[[90818191,12,8],[90819091,8,8],[90918091,8,5],[91818091,12,5],[900891901,9,8],[991890991,9,5]];
function counts(m,s,t,n){
 let row=new Map([[s*11,1n]]);
 for(let i=0;i<n;i++){
  const next=new Map();
  for(const [j,v] of row){
   const c=Math.floor(j/11), f=j%11;
   for(let b=0;b<2;b++){
    const z=c+m*b+6, out=z%10, d=Math.floor(z/10);
    const g=(out===6||out===7)?f:f?-1:out+1;
    if(g<0)continue;
    const k=d*11+g;
    next.set(k,(next.get(k)??0n)+v);
   }
  }
  row=next;
 }
 return Array.from({length:11},(_,f)=>row.get(t*11+f)??0n);
}
for(const [m,n,d] of cases){
 const C=(m-1)/9;
 for(const [a,b,f] of [[0,C,d],[C,0,13-d]]){
  for(let l=0;l<n;l++)if(counts(m,a,b,l).some(v=>v))throw Error("early");
  if(counts(m,a,b,n).some((v,j)=>v!==(j===f+1?1n:0n)))throw Error("ties");
 }
}
```

The clean connectivity certificate is unchanged; this counts optimizers after restoring physical digits. It separates two effects that can otherwise be confused: shortest literal bridges are transported by reflection, but normalized binary-as-physical bridges need not be. Archive links: [actual-cell converse excess](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/05-knowledge/results/session51_structural_errors_relational_packets_20261024/blue-defect-wiring/sources/converse-THEOREM.md), [signed anchor collisions](https://github.com/eliottcassidy2000/math/commit/696cbba6df68889178314ce986ba7f3a845c46b0), [physical Collatz first hit](https://github.com/eliottcassidy2000/math/commit/ae76c0a53e21730173c5a661e55022b8e3222630). This finite count does not imply a claim on pi's digits.
