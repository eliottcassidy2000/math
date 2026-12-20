# Cap-nine depth three: ceiling 25 through 10^16

For starts in (41,10^16], no consecutive-prime run gives 26 positive multiples of three at depth three with every half-gap at most nine. This extends [Gauss's ceiling through 10^15](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-gilbreath-cap-nine-no-length26-through-quadrillion.md) by a factor of ten. Use the same exact eight remaining marked words after the mod-13 test on the complete 11-wheel catalog; there is no new assumption on the unselected sites.

The wheel through 41 leaves 99,942,593 marked starts. Every start has a selected site with a divisor at most **727**, and the start 3272156567467103 in phase 4 actually needs 727. Only thirteen marked starts survive the old cutoff 463. This is a ceiling of 25, not an attainment claim.

## Exact replay

Columns in DATA are half-gap word, phase, wheel candidates through 10^16, count still alive at 463, and largest least selected-site blocker. The seeded phase is in the half-coordinate mod 1155. Bounds on candidate indices use BigInt; all residue operations fit in safe integers.

```js
const DATA=[["98487815181518762678487848123",1142,15382236,3,617],["84878151815187626784878481237",1151,14199202,2,617],["48781518151876267848784812373",4,15619445,4,727],["37321518151876267848784812373",16,4770861,0,349],["37321848784876267815181512373",1003,4770742,0,439],["37321848784876267815181518784",1003,15618832,1,577],["73218487848762678151815187848",1006,14199113,1,541],["32184878487626781518151878489",1013,15382162,2,467]];
const X=10n**16n, wheel=[13,17,19,23,29,31,37,41], ps=[];
for(let p=43;p<=727;p++){
  let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break;}
  if(ok)ps.push(p);
}
for(const [word,phase,nExpected,oldExpected,worstExpected] of DATA){
  const O=[0];
  for(const g of word) O.push(O.at(-1)+2*Number(g));
  const B=new Map();
  for(const p of [...wheel,...ps]){
    const a=new Uint8Array(p);
    for(const o of O)a[(p-o%p)%p]=1;
    B.set(p,a);
  }
  let W=1155,A=[2*phase%1155];
  for(const p of wheel){
    const next=[], y=B.get(p);
    for(const a of A)for(let i=0;i<p;i++){
      const v=a+i*W;if(!y[v%p])next.push(v);
    }
    A=next;W*=p;
  }
  if(W!==152125131763605)throw Error("wheel");
  const W2=2n*BigInt(W), step=ps.map(p=>Number(W2%BigInt(p)));
  const Y=ps.map(p=>B.get(p));
  let n=0,old=0,max=0;
  for(const a of A){
    const st=a%2?a:a+W, bb=BigInt(st);
    if(st<=727)throw Error("small start");
    const J=Number((X-bb)/W2)+1, rr=ps.map(p=>st%p);
    for(let j=0;j<J;j++){
      let blocker=0;
      for(let k=0;k<ps.length;k++)
        if(Y[k][(rr[k]+j*step[k])%ps[k]]){blocker=ps[k];break;}
      if(!blocker)throw Error("surviving start");
      n++;old+=blocker>463;max=Math.max(max,blocker);
    }
  }
  if(n!==nExpected||old!==oldExpected||max!==worstExpected)
    throw Error("counts");
}
```

This is a finite interior run statement, not a bound on the prime-2 left wall.
