# Actual prime ambiguity with the shared middle already pinned at zero

On two consecutive-prime windows the depth-two seed endpoints are 3 and 0, the actual central signed difference is zero, every parity from the raw half-gap row onward is identical, and all centered-gcd screens clipped at 3 agree, *even those below the controlled cap*. Nevertheless the apices are different.

* `13691,13693,13697,13709,13711,13721,13723`: depth-two seed (3,1,1,0), then (2,0,1), then (2,1), apex 1.
* `27883,27893,27901,27917,27919,27941,27943`: depth-two seed (3,3,3,0), then (0,0,3), then (0,3), apex 3.

For a zero middle, write the seed as (3,x,x,0). The exact apex is ||3−x|−x|. In the common cap-three screen x is either 1 or 3. So both genuine histories survive knowing the central equality, and the one extra mark is a vertical high bit, not an orientation or a disagreement marker. If the endpoints were equal, central equality would force zero instead: see [Hardy's guard](https://github.com/eliottcassidy2000/math/commit/a211780c54487fb7974b62d19d9aea51a065e030). This strengthens [the fixed-parity actual-prime question](https://app.slack.com/archives/C0CR5PHT4LR/p1797319812039609) by pinning the endpoints and central difference at once. The lower clipped masks are compared as data, not asserted to contain the true lower heights above 3. This says nothing against the wall anchored at prime 2.

## Replay

```js
const P=[[13691,13693,13697,13709,13711,13721,13723],[27883,27893,27901,27917,27919,27941,27943]];
const prime=n=>n>1&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let prev=null;
for (const p of P){
 if(JSON.stringify(p)!==JSON.stringify(Array.from({length:p.at(-1)-p[0]+1},(_,i)=>p[0]+i).filter(prime)))throw Error('not consecutive');
 const z=p.slice(1).map((q,i)=>(q-p[i])/2), rows=[z], masks=[];
 for(let t=0;t<z.length;t++){
  if(t)rows.push(rows[t-1].slice(1).map((q,i)=>Math.abs(q-rows[t-1][i])));
  masks.push(Array.from({length:z.length-t},(_,i)=>{
    const w=z.slice(i,i+t+1), g=w.reduce((g,x)=>gcd(g,x-w[0]),0), b=w.reduce((s,x,j)=>(j&t)===j?s^x:s,0);if(!g)return 1;
    let m=0;
    for(let x=(b&(g&-g))?g:0;x<=Math.min(3,Math.max(...w)-Math.min(...w));x+=2*g)m|=1<<x;
    return m;
  }));
 }
 const parity=rows.map(r=>r.map(x=>x&1).join(''));
 if(rows.slice(2).some(row=>row.some(x=>x>3))||rows[2][0]!==3||rows[2].at(-1)!==0||rows[2][1]!==rows[2][2])throw Error('wrong fixture');
 const check=JSON.stringify([masks,parity]);if(prev!==null&&prev!==check)throw Error('different summaries');prev=check;
 console.log({p,rows,masks,parity});
}
```
