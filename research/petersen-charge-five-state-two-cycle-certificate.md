# Petersen's two small-characteristic exclusions are local on the spoke chart

The [full bond census](https://github.com/eliottcassidy2000/math/blob/f86a015ae15b6d5651b07163310541106a5b1fa0/research/petersen-small-characteristic-charge-exact-five-and-three.md) gives minimal charge dimensions five at 2 and three at 3. Here a **two-spoke** certificate suffices at 2, and a **one-spoke** certificate at 3: “spoke count” means the number of spokes split by the bond shore. This sharpens the locality of the obstruction, not the dimensions themselves.

Write the outer and inner vertices as O_i and I_i (i mod 5), with edges O_i O_(i+1), I_i I_(i+2), O_i I_i. A bond is a shore and complement both connected. The integral lift retains z_i=charge(O_i) and spoke sum s_i; I_i has charge s_i-z_i. Contracting the spokes yields K5; therefore the five s_i sum to zero with no proper nonempty zero-sum sublist.

## Binary: two five-cycles rule out every lift

In dimension four, use s=(1,2,4,8,15) in XOR notation. Rotation gives the change of coordinates R(s_i)=s_(i+1). The eleven bonds splitting only spoke 0 leave precisely five candidates for z_0: (3,4,8,12,14), named A,B,C,D,E. Use the same alphabet for R^(-i)z_i at each i. Thus **one-spoke tests alone do not exclude any chart**: every site independently has five states.

The bonds splitting precisely spokes 0 and j give the following allowed pairs in this alphabet. Rows and columns are in ABCDE order.
```
j=1   00100 11011 10100 10100 11110
j=2   11000 10000 11011 11000 01111
```
For the stride-two relation, {A,B} is closed, while D leads into it. Since stride two traverses the entire cyclic register, a valid assignment must use only {A,B} or only {C,E}. On {A,B} the stride-one relation forces every site to be B, but B→B is forbidden at stride two. On {C,E} stride one similarly forces C everywhere, and C→C is forbidden at stride two. No larger split is needed. This is an explicit failure of separate directional compatibility: each directed cycle has a constant accepting label, but the same label menu cannot serve both.

## Ternary: two quotient types, each fails a single seam

In dimension two, no line can support both a value and its negative, nor three occurrences of a value. The only possible multiplicity patterns across the four projective lines are 2+2+1 and 2+1+1+1. For the latter set the repeated charge to u=(1,0) and another to v=(0,1). The remaining charges are α(u+v), β(u-v) with α,β in {±1}. The v component requires β=α+1, hence α=1, β=-1, but then the u component is 2, not zero. Thus the type must be two copies each of independent u,v and a singleton u+v.

Affine index permutations i↦ai+b (mod 5) lift to graph automorphisms, swapping outer and inner cycles if a=±2. Move the singleton to index 4. The stabilizer rotates the four remaining names as a 4-cycle, so there are just two types of pairing, the parallel sides and the diagonals of that cycle. With base-3 encoding u=1, v=3, representatives are (1,1,3,3,4) and (1,3,3,1,4). In the first, the one-split bonds at spoke 1 forbid all nine choices of z_1; in the second, the one-split bonds at spoke 0 forbid all nine z_0. A nine-mask certificate in order of the forbidden charge 0,...,8 is
```
type 1 (spoke 1): 2 64 35 398 328 361 134 460 167
type 2 (spoke 0): 1 32 296 199 164 362 67 230 331
```
Masks code vertices O_0,...,O_4,I_0,...,I_4 from least to most significant bit. Each mask has exactly one split, and its total charge is zero at the named trial charge, regardless of all other z.

## Replay of the local tables and masks

```js
const E=Array(10).fill(0);
function edge(i,j){E[i]|=1<<j;E[j]|=1<<i}
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i+5,5+(i+2)%5);edge(i,i+5)}
function conn(m){let a=m&-m,t=a;while(t){let b=t&-t;t^=b;
 let n=E[31-Math.clz32(b)]&m&~a;a|=n;t|=n}return a===m}
const split=m=>(m^(m>>5))&31;
const bonds=Array.from({length:511},(_,i)=>i+1).filter(m=>conn(m)&&conn(1023^m));
const s=[1,2,4,8,15],A=[3,4,8,12,14];
const r=(x,k)=>s.slice(0,4).reduce((a,_,i)=>((x>>i)&1)?a^s[(i+k)%5]:a,0);
const bias=m=>s.reduce((a,x,i)=>((m>>(i+5))&1)?a^x:a,0);
const unary=Array.from({length:16},(_,x)=>x).filter(x=>bonds.every(m=>split(m)!==1||bias(m)!==x));
if(unary.join()!==A.join())throw Error('unary');
for(const [j,T] of [[1,'00100 11011 10100 10100 11110'],[2,'11000 10000 11011 11000 01111']]){
 const rows=A.map(x=>A.map(y=>+bonds.every(m=>split(m)!==(1|(1<<j))||bias(m)!==(x^r(y,j)))).join('')).join(' ');
 if(rows!==T)throw Error('pair table');
}
const add=(x,y)=>(x+y)%3+3*((Math.floor(x/3)+Math.floor(y/3))%3);
const neg=x=>add(x,x);
for(const [s,j,L] of [[[1,1,3,3,4],1,[2,64,35,398,328,361,134,460,167]],
                      [[1,3,3,1,4],0,[1,32,296,199,164,362,67,230,331]]]){
 L.forEach((m,z)=>{
   if(split(m)!==1<<j||!conn(m)||!conn(1023^m))throw Error('not a one-split bond');
   let c=0;for(let i=0;i<5;i++)if((m>>(i+5))&1)c=add(c,s[i]);
   c=add(c,(m>>j)&1?z:neg(z));if(c!==0)throw Error('not a forbidden charge');
 });
}
```

The two-direction comparison echoes the [named rotating-seam compatibility](https://github.com/eliottcassidy2000/math/blob/d6e16e5cc6835ff8f33e48b6ad7facb6bb756f36/research/chan-pak-rotating-seams-threefold-holonomy.md) carrier, but here the two seam maps are finite relations, not invertible rotations. Neither establishes global arithmetic descent.
