# Four counters determine every Rule 150 spatial word population

The [five-state triple language](https://github.com/eliottcassidy2000/abstract-structures/blob/b38c87a342059c690b6c3b10cdfd112bf356fdf9/abstract-concepts/rule150-five-state-spatial-triple-language.md) keeps a presence bit for each word. The analogous exact **population** problem does not need one counter per word. After the low time digits are fixed, four universal counters from the singleton determine all nonzero word populations for any finite seed, of any target width. This is a moving spatial readout counting all starts, not a stationary-center claim.

## A minimal linear register on singleton triples

Write the translated singleton row as G_t=(1+X+X²)^t. Let (A,B,C,D) count respectively 001, 010, 011, 111, including occurrences at either zero-padded edge. Reflection gives N_100=A and N_110=C. Balancing the directed edges entering and leaving the overlap vertex 01 gives N_001+N_101=N_010+N_011, hence N_101=B+C−A. The omitted 000 count is infinite and never contributes to a nonzero output word.

Read time in binary from the most significant bit. Start at (1,1,0,0) and update by

    0: (A,B,C,D) -> (B+C, B+2C+D, 0, 0)
    1: (A,B,C,D) -> (A, D, B+2C, B).

For a coarse triple (a,b,c), the two fine triples for a zero time digit are (b,0,c),(0,b,0); for a one time digit they are (a XOR b,b,b XOR c),(b,b XOR c,c). Apply these distribution rules to the counts, using integer additions. These are the same spatial maps as in the presence test, but tracking multiplicity distinguishes many different rows in the same language state. The vectors at t=0,1,2,3 have determinant of absolute value 4, so any universal linear register whose outputs include the seven nonzero triple populations needs at least four dimensions over the rationals. This lower bound concerns linear counters, not arbitrary encodings.

## Lift to every finite seed and word width

Translate the seed polynomial P into [0,S]. Given target width k, choose a dyadic scale H>S+k−1. Write t=Hq+r, 0≤r<H. By Frobenius the row is

    P(X)(1+X+X²)^r · G_q(X^H).

Fix the start residue a modulo H and write a start as Hj+a. The low tile is supported in [0,S+2r]. The k output sites can therefore involve only coarse indices in [j+ceil((a−S−2r)/H), j+floor((a+k−1)/H)]. Its width in real index units is (S+2r+k−1)/H<3, so there are at most three consecutive integer indices. Pad to a triple by ignoring unused bits.

For this start residue, each coarse triple maps by the low tile to exactly one fine word. As j ranges over the integers the coarse triple is seen at every start, once. Sum the coarse multiplicities over all coarse words mapping to a desired nonzero fine word, and then over all H start residues. The all-zero coarse word never maps to a nonzero word. This gives an integer linear readout of the same four counters, depending only on P,k,r. After preprocessing those fixed readout weights, each time query uses O(log t) integer register operations plus its fixed readout, not a simulation of the large CA row. An explicit all-word output can of course cost more than one count query.

This is the count version of the [five-phase support compression](https://github.com/eliottcassidy2000/math/blob/0f0e15d798ad4b5da2bf21c65f9d75211f44202e/research/rule150-all-width-spatial-languages-five-phase-compression.md). It shows exactly why a language-state label and a population register can carry different information. The aggregate-to-local distinction also matters for the Gilbreath signed integer fold and for Rule 30's nonlinear source: neither is established by a finite register for an additive comparison rule.

## Replay

5,632 independent row/count-vector comparisons: 2,048 singleton rows at width three, and four fixed seeds, 128 rows and seven widths for the lift.

```js
const next=p=>p^(p<<1n)^(p<<2n);
const bit=(p,j)=>j<0?0:Number((p>>BigInt(j))&1n);
function four(t){
 let A=1,B=1,C=0,D=0;
 for(const e of t.toString(2)){
  if(e==="0")[A,B,C,D]=[B+C,B+2*C+D,0,0];
  else [A,B,C,D]=[A,D,B+2*C,B];
 }
 return [0,A,B,C,A,B+C-A,C,D];
}
function direct(p,k,D){
 const out=new Int32Array(1<<k);
 for(let x=1-k;x<=D;x++){let w=0;
  for(let j=0;j<k;j++)w=2*w+bit(p,x+j);
  if(w)out[w]++;
 }return out;
}
function lift(seed,D,t,k){
 let B=1;while(B<=D+k-1)B*=2;
 const r=t%B,C=four(Math.floor(t/B));let F=seed;
 for(let j=0;j<r;j++)F=next(F);
 const out=new Int32Array(1<<k);
 for(let a=0;a<B;a++){
  const z=Math.ceil((a-D-2*r)/B);
  if(Math.floor((a+k-1)/B)>z+2)throw Error("more than three coarse bits");
  for(let w=1;w<8;w++){let pat=0;
   for(let j=0;j<k;j++){
    let b=0;
    for(let i=0;i<3;i++)b^=((w>>(2-i))&1)&bit(F,a+j-B*(z+i));
    pat=2*pat+b;
   }
   if(pat)out[pat]+=C[w];
  }
 }
 return out;
}
let checked=0, s=1n;
for(let t=0;t<2048;t++){
 const a=direct(s,3,2*t);
 if(a.join()!==four(t).join())throw Error(["triple",t]);
 s=next(s);checked++;
}
for(const seed of [1n,9n,103n,177n]){
 const D=seed.toString(2).length-1;
 let p=seed;
 for(let t=0;t<128;t++){
  for(let k=1;k<=7;k++){
   if(lift(seed,D,t,k).join()!==direct(p,k,D+2*t).join())throw Error([seed,t,k]);
   checked++;
  }
  p=next(p);
 }
}
console.log(checked);
```
