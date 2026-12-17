# One 18-wire Frobenius orbit corrects two wrong cross-swap reports

For the [cross-sheet name-swap audit](https://github.com/eliottcassidy2000/math/blob/29bce2a1bd0d0325caaa7faac049b47059ecdd6b/research/gauss-period37-cross-swap-pooled-audit.md), retain its restriction to no fault or one swap of two different sheet labels. The two perfect nominal gauges are 70844 and 105457. Every audit wire is an even XOR of registry bits. Frobenius must act by a permutation of observed wires.

A **single orbit of 18 wires corrects two arbitrary wrong reports**, or five erasures, even if the same bank must be usable for both known nominal gauges. The exact maximum minimum distance of an 18-wire bank is **six**, so no 18-wire bank corrects three arbitrary wrong reports. Eighteen was already necessary to identify the swap without errors, hence it is still optimal for two errors. This is about registry audits, not prime-gap heights.

## Construction and finite optimality check

Use the vertex order obtained by doubling the antipodal direction starting at 1. Take the bits of **2959** (least significant bit first) as the mask of the first wire, and all 18 rotations of that mask as the bank. Track the XOR against the known nominal registry, then decode by nearest valid swap or no-change syndrome. Two candidates differ by a set of size 2 or 4, and report distance is the number of rotated wire masks meeting that set oddly.

The union of possible differences for the two gauges, after saturation by Frobenius and identifying each orbit with its smallest integer, consists of 181 orbits. There are exactly the same 181 orbits for each gauge separately. Even masks, modulo cyclic rotation, give the following distribution of minimum distance when their distinct rotations comprise the bank:
```
orbit length     d=0     d=2     d=4    d=6
 1                 1       0       0      0
 3                 2       0       0      0
 6                 4       0       0      0
 9                56       0       0      0
18                84    1288    5856     24
```
The prior clean lower bound in fact forces at least one 18-cycle of physical wires: identification needs the repeated degree-six factor, which shorter permutation cycles do not carry. Thus checking single-orbit 18-wire banks gives the absolute optimum among 18-wire permuted banks, not just among the masks in the table.

## Replay

```js
const Q=1<<18, G=[70844,105457], c=[1];
while(c.length<18){let j=2*c.at(-1)%37;c.push(Math.min(j,37-j));}
const rot=x=>(x>>>17)|((x<<1)&(Q-1));
const P=new Uint8Array(Q);
for(let i=1;i<Q;i++)P[i]=P[i>>1]^(i&1);
function orbit(x){
 let m=x,n=1;
 for(let y=rot(x);y!==x;y=rot(y)){m=Math.min(y,m);n++;}
 return [m,n];
}
const diff=G.map(g=>{
 const E=[0],D=new Set();
 for(let i=0;i<18;i++)for(let j=i+1;j<18;j++)
   if(((g>>(c[i]-1)^g>>(c[j]-1))&1)===1)E.push((1<<i)^(1<<j));
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)
   D.add(orbit(E[i]^E[j])[0]);
 return D;
});
const [D,F]=diff;
if(D.size!==181||F.size!==181||[...D].some(x=>!F.has(x)))throw Error("difference sets");
const H={}, good=[];
for(let x=0;x<Q;x++)if(!P[x]){
 const [r,n]=orbit(x);
 if(x!==r)continue;
 let m=18;
 for(const d of D){
  let w=0;
  for(let z=x,i=0;i<n;i++,z=rot(z))w+=P[z&d];
  m=Math.min(m,w);
  if(m===0)break;
 }
 const k=n+":"+m;
 H[k]=(H[k]??0)+1;
 if(m===6)good.push(x);
}
const expected={"1:0":1,"3:0":2,"6:0":4,"9:0":56,
                "18:0":84,"18:2":1288,"18:4":5856,"18:6":24};
for(const k of new Set([...Object.keys(H),...Object.keys(expected)]))
 if(H[k]!==expected[k])throw Error(JSON.stringify(H));
if(good.length!==24||good[0]!==2959)throw Error(good);
```
