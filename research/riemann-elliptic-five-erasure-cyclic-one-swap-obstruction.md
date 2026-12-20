# Five erasures: a one-swap obstruction around the cyclic witness

Start from [the 27-lane cyclic witness](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md), the cyclic orbits of 3, 11 and 37 in nine binary coordinates. Delete one lane, and allow replacing at most one other lane by any nonzero lane not already retained. **Even allowing an arbitrary new basis of the nine named CM rows, the eligible characters span at most three dimensions** in every resulting length-26 bank with ambient distance at least six. This is a local exclusion, not a proof that 26 lanes are impossible.

By rotation take the first deletion to be one of 3, 11, 37. Delete any second lane and insert any allowed lane (reinserting the second covers a simple puncture). For a potential CM row a, let C(a) be its word on the 25 retained coordinates. If a 26-lane bank works, its split-side code is binary [26-wt(a),8,>=6]. Puncture once and apply the radius-two Hamming bound: length 14 would need 1+14+91<=2^6, which fails, and smaller lengths also fail. So wt(C(a))<=10. Each competing character b other than 0,a must have at least six ones outside the support of a. Before insertion fewer than five rules a out, and exactly five forces the new lane x to satisfy a·x=0 and b·x=1. The ambient test is the same forcing for all retained words of weight five. Rank the surviving eligible a.

```js
function wt(x){let n=0;while(x){x&=x-1;n++;}return n;}
const X=[];for(let t of [3,11,37])for(let i=0;i<9;i++){
  X.push(t);t=((t<<1)&511)|(t>>8);
}
const E=Array.from({length:512},(_,a)=>Uint8Array.from({length:512},(_,x)=>wt(a&x)&1));
const C=Array.from({length:512},(_,a)=>X.reduce((m,x,i)=>m|(E[a][x]<<i),0));
function rank(L){
  let R=[],d=0;
  for(let a of L)for(let j=8;j>=0;j--)if(a>>j&1){
    if(R[j])a^=R[j];else{R[j]=a;d++;break;}
  }
  return d;
}
let best=0;
for(const i of [0,9,18])for(let j=0;j<27;j++)if(j!==i){
  const D=C.map(c=>c&~((1<<i)|(1<<j)));
  if(D.slice(1).some(c=>wt(c)<5))continue;
  const ambient=[];
  for(let a=1;a<512;a++)if(wt(D[a])===5)ambient.push(a);
  const rows=[];
  for(let a=1;a<512;a++){
    if(wt(D[a])>10)continue;
    let face=[],good=true;
    for(let b=1;b<512;b++)if(b!==a){
      const k=wt(D[b]&~D[a]);
      if(k<5){good=false;break;}
      if(k===5)face.push(b);
    }
    if(good)rows.push([a,face]);
  }
  for(let x=1;x<512;x++){
    if(X.some((a,k)=>a===x&&k!==i&&k!==j)||ambient.some(a=>!E[a][x]))continue;
    best=Math.max(best,rank(rows.filter(([a,F])=>!F.length||(!E[a][x]&&F.every(b=>E[b][x]))).map(([a])=>a)));
  }
}
if(best!==3)throw Error("unexpected rank");
```

The eligibility test may keep a word with weight above ten after insertion, but its comparison test would then have to exhibit a forbidden shortened split-side code for it to survive as part of a basis. Keeping such words as candidates can only strengthen this upper bound on eligible rank.
