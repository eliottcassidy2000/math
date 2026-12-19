# Four prime-wheel sites and nine colors rows give a full finite reset

On the 8,192-half-gap measured Gilbreath panel starting at prime 3, supply cap 36, source residues mod 8, and measured off-wall colors only in rows 1 through **9**. No positive-depth wall colors, exact individual half-gaps, or additional prime anchors are used. Either of the two wheel banks **{3,5,7,8}** and **{8,10,11,12}**, testing odd primes through 13 at those sites, certifies the entire wall. The wheel verifies the wall through depth 83; a separate wheel-free scan forces all off-wall values at depth 83 to be binary. The later integer differences are XOR and remain binary.

This composes the [four-site wheels](https://github.com/eliottcassidy2000/math/blob/ea447e0a046c2c553de19b497667c9e23f86f0b6/research/gilbreath-widened-wheel-menu-four-sites-and-three-site-handoff.md) with the [binary-row reset verifier](https://github.com/eliottcassidy2000/math/blob/15dc311a5ebd07b4bc7f461fe4be66e0eea3ce17/research/riemann-gilbreath-eight-wheel-thirteen-rows-full-reset.md). Four sites expend more divisibility predicates than the latter bank but need four fewer entire color rows. The nine-row wall scans peak at 506 and 7,314 retained states respectively; the common wheel-free scan peaks at 8,556.

With only eight color rows the off-wall reset still verifies, but both of these four-site banks leave seven bad histories at append 84. For {3,5,7,8}, no one or pair of individual bits from row 9 clears the seven histories under this fixed finite startup verifier. This last negative result is local to that observer: these histories are not claimed to splice into the entire measured suffix. To verify the pair test, store a bitset of candidate pairs that remain compatible with *some* path to each state. On each append remove the pairs touching a newly disagreed-with bit. OR when merging equivalent states, and OR across final bad states. Every candidate pair still appears in the final OR. The run considers all three color bits at every off-wall row-9 address through append 84.

## Replay

Load the JavaScript from the linked binary-row reset verifier through the definition of `sparse`, stopping before `const eight`. Append the following for the full positive result:

```js
const W=[3,5,7,11,13], banks=[[3,5,7,8],[8,10,11,12]];
for(const H of [8,9]){
 const read=(_n,j)=>j<=H, off=sparse(N,read,{},false,83);
 if(off.witness[83])throw Error("not binary off the wall");
 for(const b of banks){
  const r=sparse(84,read,Object.fromEntries(b.map(i=>[i,W])),true,83);
  if(r.bad!==(H===8?7:0))throw Error("wall result");
 }
}
```

For the local pair test, instead load only through `step` (before `function sparse`) and append:

```js
const bank=new Set([3,5,7,8]),pp=[3,5,7,11,13],Pp=[];
for(let i=0;i<222;i++)for(let j=i+1;j<222;j++)Pp.push([i,j]);
const full=(1n<<BigInt(Pp.length))-1n, kill=Array(222).fill(0n);
Pp.forEach(([i,j],k)=>{let z=1n<<BigInt(k);kill[i]|=z;kill[j]|=z;});
let data=[],live=[{d:[],p:3,bad:false,bits:full}];
for(let n=1;n<=84;n++){
 data=step(data,actual[n-1]);let next=new Map();
 const stop=Array(8).fill(0n);
 if(n>=11)for(let d=1;d<8;d++)for(let j=0;j<3;j++)if(d>>j&1)stop[d]|=kill[3*(n-11)+j];
 for(let {d,p,bad,bits} of live)for(let u=data[0]&7||8;u<=36;u+=8){
  let m=p+2*u;if(bank.has(n)&&pp.some(q=>m!==q&&m%q===0))continue;
  const f=step(d,u).slice(0,84);
  if(f.some((x,j)=>j&&j<=8&&n!==j+1&&(x^data[j])&7))continue;
  const B=bad||f.at(-1)>1,phase=n<8?m:0;
  const k=String.fromCharCode(...f)+"|"+phase+"|"+Number(B),z=bits&~stop[(f[9]^data[9])&7];
  if(next.has(k))next.get(k).bits|=z;else next.set(k,{d:f,p:phase,bad:B,bits:z});
 }
 live=[...next.values()];
}
let bad=0n;for(let a of live)if(a.bad)bad|=a.bits;
const names=Pp.filter((_,i)=>!(bad>>BigInt(i)&1n)).map(a=>a.map(i=>[11+Math.floor(i/3),1<<(i%3)]));
if(names.length)throw Error('unexpected pair');
```

Finite measured inputs only. Neither the colors nor an infinite reset is deduced from primality.
