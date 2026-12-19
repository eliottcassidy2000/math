# Exact Rule 150 word populations at half scale: five linear counters are sharp

The [four-counter population theorem](https://github.com/eliottcassidy2000/math/blob/6620345781124658926084f37b5ab9c9e64c2bd5/research/rule150-all-width-word-populations-four-counter-register.md) uses a dyadic scale H≥D+ℓ so the high-time interface consists of three bits. The [half-scale language test](https://github.com/eliottcassidy2000/math/blob/0da173f518a04649b1aabeebe4d663220fa2b615/research/rule150-finite-seed-spatial-language-periodicity-dichotomy.md) permits 2H≥D+ℓ by retaining four bits. It has a corresponding count theorem: five counters with a fixed linear output map suffice, and five are necessary if the same high-time linear map must output all quadruple populations without being told high-time parity. Four counters plus a separate parity-dependent output map also suffice. Thus the additional linear dimension is exactly the parity-gated count, not a larger table of all 15 nonzero words.

## Register and its output

Write A,B,C,D for the singleton counts of 001,010,011,111 and E for the singleton count of 0010, with zero padding on both sides. The initial register is (1,1,0,0,1). On reading the next binary time digit, update by

    0: (A,B,C,D,E) -> (B+C, B+2C+D, 0, 0, B+C)
    1: (A,B,C,D,E) -> (A, D, B+2C, B, 0).

For each representative below, its reversed word has the same count. Words not shown up to reversal have zero finite nonzero population.

| Word | Count |
|---|---:|
| 0001 | A |
| 0010 | E |
| 0011 | A−E |
| 0101 | B−E |
| 0110 | C−D |
| 0111 | D |
| 1011 | C−A+E |

These identities follow by distributing each padded parent triple (a,b,c) to the two fine window positions. At even time use quadruples (a,0,b,0), (0,a,0,b); at odd time use (a XOR b,b,b XOR c,c), (a,a XOR b,b,b XOR c). Reflection completes the parent triple counts, and the two incoming and outgoing word edges at overlap state 01 give N_101=B+C−A. At even time, the new count E equals the new A, while at odd time E vanishes. This supplies both the update and all displayed linear relations.

## Sharpness and lift

The five columns 0001,0010,0101,0110,0111 on rows t=0,1,2,3,5 give the integer matrix

```
1 1 0 0 0
1 0 0 0 1
1 1 2 0 0
1 0 1 2 0
1 0 0 0 3
```

with determinant −8. Thus fewer than five coordinates cannot span all outputs by an unchanging linear map, even if register updates were allowed to be nonlinear. If an output map is permitted to know high-time parity, it may compute E by selecting either A or 0; that is the exact extent of this lower bound.

For a finite seed P supported in [0,D] write t=Hq+r and use the low tile P(X)(1+X+X²)^r. A fine width-ℓ window sees at most four consecutive eligible translates on the H lattice, since their potential starts occupy a span D+2r+ℓ−1<4H. At a fixed spatial start residue modulo H there is one map from each of the 16 coarse words to the fine word; as the start ranges over that residue class each coarse occurrence is counted once. The all-zero coarse word contributes to no nonzero fine population. Summing the linear readouts of the coarse counts over start residues proves the lift at half scale. This counts moving windows and does not compute a stationary nonlinear Rule 30 column.

## Replay

There are 9728 direct comparisons: 2048 singleton quadruple vectors and all target widths 1–8 for 160 rows of each of six finite seeds.

```js
const next=x=>x^(x<<1n)^(x<<2n);
const bit=(x,n)=>n<0?0:Number(x>>BigInt(n)&1n);
function register(t){
 let A=1,B=1,C=0,D=0,E=1;
 for(const b of t.toString(2)){
  if(b==="0")[A,B,C,D,E]=[B+C,B+2*C+D,0,0,B+C];
  else [A,B,C,D,E]=[A,D,B+2*C,B,0];
 }
 return [0,A,E,A-E,E,B-E,C-D,D,A,0,B-E,C-A+E,A-E,C-A+E,D,0];
}
function direct(x,n,k){
 const z=Array(1<<k).fill(0);for(let i=1-k;i<=n;i++){let w=0;for(let j=0;j<k;j++)w=2*w+bit(x,i+j);if(w)z[w]++;}return z;
}
function lift(seed,t,k){
 const d=seed.toString(2).length-1;let B=1;while(2*B<d+k)B*=2;
 const r=t%B,V=register(Math.floor(t/B)),out=Array(1<<k).fill(0);let F=seed;
 for(let i=0;i<r;i++)F=next(F);
 for(let a=0;a<B;a++){
   const j=Math.ceil((a-d-2*r)/B);
   if(Math.floor((a+k-1)/B)-j>=4)throw Error("wide interface");
   for(let v=1;v<16;v++){let u=0;for(let y=0;y<k;y++){let z=0;for(let i=0;i<4;i++)z^=((v>>(3-i))&1)&bit(F,a+y-B*(j+i));u=2*u+z;}if(u)out[u]+=V[v];}
 }
 return out;
}
let checked=0, u=1n;for(let t=0;t<2048;t++){if(direct(u,2*t,4).join()!=register(t).join())throw Error(t);u=next(u);checked++;}
for(const s of [1n,9n,103n,177n,347n,723n]){const d=s.toString(2).length-1;let u=s;for(let t=0;t<160;t++){for(let k=1;k<=8;k++){if(direct(u,d+2*t,k).join()!=lift(s,t,k).join())throw Error([s,t,k]);checked++;}u=next(u);}}
console.log(checked);
```
