# A second local digit replaces multi-prime vetoes on two Collatz tapes

The [three-clock length-67 result](https://github.com/eliottcassidy2000/math/blob/d8a11153dd7290be59d82fd894b18860d6c6d2a7/research/collatz-length67-three-clock-sharp-prime-ceiling-43.md) uses residue-field flags, for which the prime ceiling 43 is sharp. The same actual tape is already excluded by **one read modulo 7²**. The last length-70 tape in the [whole-ascent certificate](https://github.com/eliottcassidy2000/math/blob/13caa4a4c536d3a9a65aae237f54d615ff449338/research/collatz-third-square-join-exclusion-70-shared-parity.md), previously vetoed using 5 and 73, is excluded by **one read modulo 31²**. Finally the [displayed length-73 tape at landing 4](https://github.com/eliottcassidy2000/math/blob/aabe4b8146771e85bfee552a9cfdf56880f2b424/research/collatz-landing-four-length73-mod-seven-shared-exponent-veto.md) fails at **11 alone**. These simplify actual vetoes, not the full length-73 layer. The genuine (32,32) pair survives.

## Two mechanisms for retaining a precision digit

Use the established seed B=(8J v_e²+K)/P and Pell state (1+√6)U^e, U=5+2√6. At landing 4 the third raw square, multiplied by the square (16HP)², becomes (8J ca v_e²+ca K+16coP)(16HP), with H,ca,co read from the fixed reverse word as in the replay. Thus its residue is necessary, not sufficient for a third join. No table seam is required.

**Length 67, modulus 49.** The entire Pell clock satisfies U⁸≡1 mod 49 (indeed U⁸≡1+196√6 mod 343). The necessary dyadic address gives e≡0 or 5 mod 8. The cleared expression is 37v_e²+26 mod 49 and takes values 14 and 26 on those classes. The first has exactly one factor of 7; the second reduces to the nonsquare 5 mod 7. Reduction to the residue field accepts the first branch as zero. Keeping the exact lift of that zero rejects it without a new prime or a longer phase cycle.

**Length 70, modulus 961.** The cleared expression is 124v_e²+310=31(4v_e²+10) mod 961. Here U's period does grow, from 32 modulo 31 to 992 modulo 961. The coefficient 124 already has one factor of 31, so the new digit of v_e² is irrelevant. The necessary dyadic address is e≡21 or 24 modulo 32 and the two cleared residues are 806=31·26 and 930=31·30, both of valuation exactly one. This replaces only the final separate-prime survivor veto of the cited complete census; no new enumeration is needed for that substitution.

**Displayed length 73, modulus 11.** The integrality mark gives e≡1 mod 3. The Pell clock has U³≡1 mod 11 and the cleared expression v_e²+2 is 7 there, a nonsquare. The 13/41 overlap remains a valid demonstration of a shared-state conflict; it is unnecessary to veto this particular word.

The transferable distinction from the absolute-shtuka tube discussion is between residue values and the first nonzero valuation. A higher digit can be cheap in two exact ways: the whole clock may already lift without growing, or the coefficient may erase the new clock digit while exposing one more digit of the target. This does not replace the shared-prime CRT tests for tapes where neither effect applies.

## Standalone replay for the displayed words

```js
const U=[5n,2n],P=14755320499n,J=3n**20n,K=92064214136n,D=16n;
const w67="0011100011111110000110110110110110001111111101111101100111011010111";
const w70="0011100011111110000110110110110110101111101000011111110011111111001011";
const w73="0011101011111110001011011011011000110111111011111111111111111111111111000";
const m=(a,p)=>(a%p+p)%p;
const mul=([a,b],[c,d],p)=>[m(a*c+6n*b*d,p),m(a*d+b*c,p)];
function pow(n,p){let a=[1n,0n],b=U;for(n=BigInt(n);n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function proof(w,p,es){
 let H=1n,c=-7n;for(let b of w){c=2n*c-(b==="1"?H:0n);if(b==="1")H*=3n;}
 const ca=27n*(2n**BigInt(w.length)+H),co=c-7n*H,F=D*H*P;
 const A=m(8n*J*ca*F,p),B=m((ca*K+D*co*P)*F,p);
 return [A,B,...es.map(e=>{const v=mul([1n,1n],pow(e,p),p)[1];return m(A*v*v+B,p);})].map(Number);
}
const assert=(b)=>{if(!b)throw Error("certificate");};
assert(pow(8,49n).join()==="1,0"&&pow(8,343n).join()==="1,196");
assert(pow(3,11n).join()==="1,0");
assert([4920977179n,13043710528n,5666050279n,12298637428n].every(e=>e%3n===1n));
for(const [s,expected] of [[proof(w67,49n,[0,5]),"37,26,14,26"],[proof(w73,11n,[1]),"1,2,7"]]){
 if(s.join()!==expected)throw Error(String(s));
}
assert(![...Array(49).keys()].map(x=>x*x%49).includes(14));
assert(![...Array(49).keys()].map(x=>x*x%49).includes(26));
assert(![...Array(11).keys()].map(x=>x*x%11).includes(7));
assert(pow(32,31n).join()==="1,0"&&pow(992,961n).join()==="1,0");
assert([23573,64920,89109,130456].map(e=>e%32).join()==="21,24,21,24");
for(let e=0;e<992;e+=32){
 assert(proof(w70,961n,[e+21,e+24]).join()==="124,310,806,930");
}
```
