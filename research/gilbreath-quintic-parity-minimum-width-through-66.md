# Parity-minimum quintic aperture: the literal unit needs at least 67 slots

For a quintic Newton repair with exactly 32 distinct flips, the smallest width at which the payment can be **coprime to 6** is **58 slots**, and the unique normalized mask there up to overall sign pays 43,505 in absolute value. For the **literal ±1** no mask exists through **66 slots**. This sharpens the [50-slot exclusion](https://github.com/eliottcassidy2000/math/blob/802cceb76f702650e17b4c700ec4315d4d2b6cde/research/gilbreath-quintic-50-slot-phase-extremum-excluded-by-quartic.md); it does not find the exact unit aperture. The known [247-span unit](https://github.com/eliottcassidy2000/math/blob/ecbc7a8960a9ef04ff30e8059e11272f03d55e6d/research/littlewood-gilbreath-literal-newton-units-optimal-support-grades-five-eleven.md) is a separate upper bound.

The 58-slot witness with even adds is
```
add:  0,2,8,12,14,18,20,24,32,36,38,44,48,50,54,56
drop: 1,3,7,9,13,19,21,25,33,37,39,43,45,49,55,57
```
It pays −43,505 and has no other nonzero reading through grade 5.

## Necessary phase profiles, then the actual integer match

At support 32 and an odd payment, equality at −1 forces physical signs to agree with address parity up to overall sign. Normalize the first selected slot to 0; a mask of width N has both endpoints selected. At the primitive cube root, a quintic payment coprime to 3 gives exact uniformizer valuation five. If C_i are the three signed residue counts then C_0+C_1+C_2=0 and evaluation is (C_0−C_2)+(C_1−C_2)ζ. Valuation five implies the differences are multiples of 9 and their quotients sum to 0 mod 3 (the extra uniformizer). Hence all C_i are multiples of 9; the quotients C_i/9, already summing to zero, are distinct mod 3 because another uniformizer would make both differences divisible by 27. Since |C_i|≤16, their values are a permutation of −9,0,9. This is the [ternary phase argument](https://github.com/eliottcassidy2000/abstract-structures/blob/4e4818704a1fb8ca08f0cc6711c22bdd59fc8c8c/concepts/marked-integral-lattice/odd-prime-phase-histogram-and-ternary-sextic.md) specialized to the parity-minimum quintic.

Enumerate allowed count profiles for each parity and residue, then hash the first four actual Newton moments on the smaller side and match the larger side. For each match compare the fifth moment. There is no numerical tolerance. The counts of pairs passing the first four actual moments at widths 51–66 are

```
51: 0
52: 0
53: 0
54: 0
55: 0
56: 0
57: 0
58: 1
59: 0
60: 0
61: 4
62: 8
63: 2
64: 4
65: 0
66: 16
```

Widths below 50 fail the [parity–ternary screen](https://github.com/eliottcassidy2000/math/blob/0c5d80bc06b002140f09370b1b638e1a09381bf3/research/gilbreath-parity-minimum-units-ternary-aperture.md), and width 50 fails the separate quartic inequality cited above. This is a support-width result on unrestricted frozen slots, not any claim about prime-gap realizability.

## Replay

```js
function bin(x,k){let z=1;for(let i=1;i<=k;i++)z=z*(x-i+1)/i;return z;}
const P=[[9,0,-9],[9,-9,0],[0,9,-9],[0,-9,9],[-9,9,0],[-9,0,9]];
function search(N){
 const J=Array.from({length:N},(_,x)=>Array.from({length:5},(_,i)=>bin(x,i+1)));
 const V=Array.from({length:2},(_,p)=>Array.from({length:3},(_,r)=>J.flatMap((_,x)=>x%2===p&&x%3===r?[x]:[])));
 const D=V.map((R,p)=>R.map(W=>{
  const forced=W.filter(x=>x===0||x===N-1), A=W.filter(x=>!forced.includes(x));
  const f=[0,0,0,0,0];for(const x of forced)for(let j=0;j<5;j++)f[j]+=J[x][j];
  return Array.from({length:W.length+1},(_,k)=>{
   const out=[];
   function g(i,k,s){
    if(!k){out.push(s);return;}
    for(let j=i;j<=A.length-k;j++)g(j+1,k-1,s.map((y,l)=>y+J[A[j]][l]));
   }
   if(k>=forced.length)g(0,k-forced.length,f);return out;
  });
 }));
 const loop=(s,C,fn)=>{
  for(const a of D[s][0][C[0]])for(const b of D[s][1][C[1]])for(const c of D[s][2][C[2]])
   fn(a.slice(0,4).map((x,i)=>x+b[i]+c[i]).join(","),a[4]+b[4]+c[4]);
 };
 let pairs=0, units=0, uniquePayment=null;
 for(let a=0;a<=V[0][0].length;a++)for(let b=0;b<=V[0][1].length;b++)for(const d of P){
  const A=[a,b,16-a-b], B=A.map((x,i)=>x-d[i]);
  if(A.some((x,i)=>!D[0][i][x]?.length||!D[1][i][B[i]]?.length))continue;
  const C=[A,B], count=s=>C[s].reduce((n,k,i)=>n*D[s][i][k].length,1), s=count(0)<=count(1)?0:1;
  const map=new Map();loop(s,C[s],(k,p)=>{const a=map.get(k)??[];a.push(p);map.set(k,a)});
  loop(1-s,C[1-s],(k,p)=>{for(const q of map.get(k)??[]){pairs++;if(Math.abs(p-q)===1)units++;uniquePayment=s?p-q:q-p;}});
 }
 return {N,pairs,units,uniquePayment};
}
const want=[0,0,0,0,0,0,0,1,0,0,4,8,2,4,0,16];
for(let N=51;N<=66;N++){
 const z=search(N);if(z.pairs!==want[N-51]||z.units||N===58&&z.uniquePayment!==-43505)throw Error(JSON.stringify(z));
 console.log(z);
}
```

The [dyadic popcount law](https://github.com/eliottcassidy2000/abstract-structures/blob/18ed0480624dbff5df5236edf77691a628bcf817/concepts/marked-integral-lattice/dyadic-phase-histogram-popcount-law.md) is a complementary phase projection. The [fixed-reading product partition](https://github.com/eliottcassidy2000/math/blob/20ce0518ca7cbc2cf7918871bdff5249b8c55c16/research/gilbreath-prime-residue-fixed-cap-cover-and-pair-thresholds.md) and the [CRT private-address count](https://github.com/eliottcassidy2000/math/blob/930e7f7706ec639eb8803b2b0dc977d92830e10b/research/gilbreath-one-tie-crt-cover-phase-rigidity.md) offer the same distinction between a residue screen and named realizability.
