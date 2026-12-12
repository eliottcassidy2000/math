# Why a free-sign mod-8 prime screen barely strengthens the Gilbreath parity phase

The [binary phase decoder](https://github.com/eliottcassidy2000/math/commit/6fffbe722db8436f33f663019667a524e9a7a4f2) is exact for the low bit, and [Fermat's digit-reversal theorem](https://github.com/eliottcassidy2000/math/commit/dce457db03b82e26e967a42356786c59a203a431) optimizes where to sample that bit. The next question is whether adding a single higher residue bit makes a substantial difference without enforcing signs.

**Answer: almost never in the free-sign relaxation.** On the 128-slot order-85 phase, precisely four out of the 2^85 low-bit words can gain any extra restriction from original residues mod 8. But original mod 16 can see a real obstruction even outside those four phases.

## Model and exact criterion

Normalize odd input values to x=(p−1)/2. Original residues mod 8 are x mod 4. On a cyclic power-of-two phase let T=S−I, Δ=1+S over F₂, and w=x mod 2. Use the positive first differences T x (as for consecutive increasing primes on an open strip). Afterwards allow every output coordinate to choose either sign of its incoming difference independently. The cycle is just a phase model, with the same signed shift at wraparound; it is not a cyclic prime list. Ask for the row after d differences to be zero mod 4.

For d≥3 the exact criterion, writing x=w+2h using the canonical 0/1 lift of w, is

    Δ^d w = 0, and either Δ²w ≠ 0 or Δ^d h = 0.

Necessity of the first condition holds under any signs. Suppose it holds and let j be the first order with Δ^j w=0. If j≥3, then Δ^(j−1)w is the nonzero constant word, hence the whole row at step j−1 is odd. Since j−1≥2, its signs are free. Either odd residue mod 4 has a unique sign sending it to 1, so set that entire row to 1 and the next to zero. This works regardless of the high bits or signs earlier in the array. If Δ²w=0, the low word is 2-periodic, so after the fixed first step all later output differences are even. Sign choices have no effect on an even residue mod 4. Thus the last row is T^d x. The 0/1 lift of a 2-periodic word is killed by T³ mod 4 because T²=−2T on 2-periodic words. What remains is precisely 2Δ^d h, proving the other direction.

The same proof works for an open strip if the low word is read from an admitted cyclic phase: when j≥3 the first all-odd row is universal wherever the row exists, and free signs flatten it. For an exceptional 2-periodic low word, check Δ^d h on the available windows instead. This does not say that actual absolute differences have freely selectable signs.

At N=128,d=85 the exceptional phases are the two constants and two alternating words. For each, the high bit must belong to an 85-dimensional code, so independent fair high bits pass with probability 2^−43. All other low phases pass the lifted modular relaxation. In this artificial model, conditional on uniform admitted low bits, the rejection fraction is exactly 2^−83(1−2^−43). This is not an estimate for the residues of selected primes or surviving wheel branches.

## Original mod 16 really can add a new obstruction

At the next doubled modulus, odd normalized residues have two classes up to sign: ±1 and ±3 mod 8. On four cyclic slots take x=(3,1,0,0) mod 8. Its low bits have nilpotency order 3, so the mod-4 screen always passes. Yet with *even the first signs free*, the first row is (±2,±1,0,±3); two of its consecutive differences necessarily lie in different sign classes, since one runs from ±1 to zero and one from zero to ±3. The second row cannot be made constant mod 8, so the third cannot be zero mod 8. This is a literal counterexample to lifting the no-go result another bit at the terminal order. It is not a cap-18 prime exclusion.

## Exhaustive replay

Run the literal modular cellular automaton backwards from zero for every input on four and eight slots, retaining a separate compulsory signed first step. Compare the stated criterion at all depths from 3 through the phase length. There are 393,728 comparisons. The final search also finds the mod-8 normalized counterexample with all first signs free.

```js
function check(N){
 const base=1<<(2*N), dict=new Uint32Array(base), flip=new Uint32Array(base);
 for(let x=0;x<base;x++)for(let i=0;i<N;i++){
    const a=(x>>(2*i))&3,b=(x>>(2*((i+1)%N)))&3;
    const z=(b-a)&3;dict[x]|=z<<(2*i);if(z&1)flip[x]|=2<<(2*i);
 }
 let G=new Uint8Array(base);G[0]=1;let checks=0;
 for(let d=1;d<=N;d++){
   const A=new Uint8Array(base);
   for(let x=0;x<base;x++){
      const s=flip[x];
      for(let b=s;;b=(b-1)&s){if(G[dict[x]^b]){A[x]=1;break;}if(!b)break;}
   }
   for(let x=0;x<base;x++){
     let w=0,h=0;
     for(let i=0;i<N;i++){w|=((x>>(2*i))&1)<<i;h|=((x>>(2*i+1))&1)<<i;}
     const diff=y=>y^((y>>1)|((y&1)<<(N-1)));
     let low=w,high=h,wd2=diff(diff(w));
     for(let i=0;i<d;i++){low=diff(low);high=diff(high);}
     // T^d on the raw low-bit lift vanishes for d>=3 if its period is 1 or 2.
     const expect=d>=3?!low&&(wd2!==0||!high):null;
     const fixed=G[dict[x]];
     if(expect!==null&&Boolean(fixed)!==expect)throw Error([N,d,x]);
     if(expect!==null)checks++;
   }
   G=A;
 }
 return checks;
}
function minus(z,m){return (-z)&(m-1);}
function stepOptions(a,m){
 let out=[[]];
 for(let j=0;j<a.length;j++){
  const z=(a[(j+1)%a.length]-a[j])&(m-1), zz=minus(z,m);
  out=out.flatMap(q=>z===zz?[q.concat(z)]:[q.concat(z),q.concat(zz)]);
 }
 return out;
}
let counter;
const d=(w)=>w.map((a,j)=>a^w[(j+1)%w.length]);
outer:for(let x=0;x<4096;x++){
 const a=Array.from({length:4},(_,j)=>(x>>(3*j))&7),w=a.map(z=>z&1);
 if(!d(d(w)).every(z=>z===1))continue;
 const m=8,good=stepOptions(a,m).some(b=>stepOptions(b,m)
    .some(c=>c.every(z=>z===c[0])));
 if(!good){counter=a;break outer;}
}
console.log({checks:[4,8].map(check),counter});
```
