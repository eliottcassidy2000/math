# The span-330 cap-nine extremizer cannot start through 10^16

Extend the [selected-site exclusion through 10^15](https://github.com/eliottcassidy2000/math/blob/d948c9d098a0db885ca3026a3c9140605bbc2ce4/research/gauss-gilbreath-cap-nine-span330-no-start-through-quadrillion.md) of the unique 28-cell word up to reversal. For starts greater than 17 and at most **10^16**, neither orientation can have all 32 selected sites prime. The new bound on the smallest selected-site blocker is sharp for this interval: the forward maximum is 401 and the reverse maximum is 617.

| Orientation | Through-41 wheel candidates | Survive 313 | Survive 401 | Survive 617 |
|---|---:|---:|---:|---:|
| Forward | 8,200,184 | 4 | 0 | 0 |
| Reverse | 8,200,325 | 3 | 2 | 0 |

For example the forward start 2943480548811191 has smallest blocker 401 and the reverse start 8673206648513689 has smallest blocker 617. All wheel candidates are above 617, so no blocker is merely a selected site equal to itself. There is no need to examine unselected holes. This lowers the actual three-layer cap-nine 28-cell ceiling to 27 in the stated start range; it does not show that 27 occurs.

## Exact replay

Use the [forced phases and word](https://github.com/eliottcassidy2000/math/blob/9ede0209c24cf465d2ea4c61cdd34836ee3e6564/research/gauss-gilbreath-cap-nine-extremal-shape-and-crt-rigidity.md). The replay uses BigInt to bound the number of periodic steps for each wheel residue, because 10^16 exceeds the safe JavaScript integer range. A candidate need not be constructed as a Number: the prime sieve advances its residues directly. Intermediate wheel residues stay below the safe integer bound.

```js
const X=10n**16n;
const word="3732184878487626781518151878489", offsets=[0];
for(const c of word) offsets.push(offsets.at(-1)+2*Number(c));
const primes=[];
for(let p=19;p<=617;p++){
  let ok=true;
  for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break;}
  if(ok)primes.push(p);
}
function scan(seed,O){
  const blocked=new Map(primes.map(p=>{
    const t=new Uint8Array(p);
    for(const o of O)t[(p-o%p)%p]=1;
    return [p,t];
  }));
  let A=[seed], w=255255;
  for(const p of [19,23,29,31,37,41]){
    const next=[];
    for(const a of A)for(let j=0;j<p;j++){
      const n=a+j*w;
      if(!blocked.get(p)[n%p])next.push(n);
    }
    A=next; w*=p;
  }
  if(w!==152125131763605||A.length!==249480||Math.min(...A.slice(0,1000))<=617)
    throw Error("wheel");
  const P=primes.filter(p=>p>41), W=2n*BigInt(w);
  const step=P.map(p=>Number(W%BigInt(p)));
  let counts=[0,0,0,0], max=0, witness=0n;
  for(const a of A){
    const start=a%2?a:a+w;
    if(start<=617)throw Error("small site");
    const nsteps=Number((X-BigInt(start))/W)+1;
    const residues=P.map(p=>start%p);
    for(let j=0;j<nsteps;j++){
      let b=Infinity;
      for(let k=0;k<P.length;k++){
        const p=P[k];
        if(blocked.get(p)[(residues[k]+j*step[k])%p]){b=p;break;}
      }
      counts[0]++;
      if(b>313)counts[1]++;
      if(b>401)counts[2]++;
      if(b>617)counts[3]++;
      if(b>max){max=b;witness=BigInt(start)+BigInt(j)*W;}
    }
  }
  return [counts,max,witness.toString()];
}
const f=scan(72461,offsets);
const r=scan(182464,offsets.slice().reverse().map(o=>330-o));
if(JSON.stringify(f)!==JSON.stringify([[8200184,4,0,0],401,"2943480548811191"]))
  throw Error("forward");
if(JSON.stringify(r)!==JSON.stringify([[8200325,3,2,0],617,"8673206648513689"]))
  throw Error("reverse");
```

The scan certifies a finite interval for the cap-nine extremizer, not an unconditional exclusion at all heights or a proof of Gilbreath's conjecture.
