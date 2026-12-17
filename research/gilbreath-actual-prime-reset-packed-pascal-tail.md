# An exact word-parallel audit for the actual Gilbreath reset

This audits both missing all-height steps in [the anchored terminal reset rule](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md): completeness of the entire right-edge reset interval, and the genuine next prime falling below its upper endpoint. It also evaluates the actual appended apex directly. It does not prove either condition for arbitrary depths.

## Why the packed state is exact

The current odd terminal is p, the right-edge interior is an even list 2*a[0],…,2*a[len−1], and the final wall height is 1. A genuine odd append q starts with integer half-carry v=(q−p)/2. At each old interior cell, write the current v into the new interior, then set v=|v−a[j]|. Write the last carry v once more before the final wall height |2v−1|.

Store all cells through the last a[j]>1 as integers and the remaining {0,1} cells as bits. Use the integer update until both the old cells and carry are binary. On a binary stretch, the fold is XOR, so for a word w the output bits are exactly the *exclusive prefix XORs* of w, toggled by the entering v. The new v is the old v XOR the parity of w. Five shift-and-XOR stages compute the inclusive prefix XORs of 32 bits; one more shift makes them exclusive. Population count updates the total exactly. This is an integer calculation, not the replacement of a hot carry by parity.

On a fixed binary stretch of width m that stays cold, the linear part of this same transport is T=L/(1+L) over F2, with L the one-cell shift and L^m=0. A boundary carry contributes a separate constant vector. Thus T^(2^r) sums the shifts by positive multiples of 2^r that are shorter than m. This is the Pascal/Frobenius viewpoint on the packed update, not a claim that any given infinite suffix stays cold.

The two reset inequalities cost no extra pass. With A=sum a[j], the upper reset endpoint is p+2(A+1). An interior center a[j] passes the suffix test iff
```
  2*a[j] + sum(a[i] for i<j) <= A + 1.
```
Cells 0 or 1 always pass, since their later sum plus the final wall already permits half-height 1. Track the maximum of the left side for just the hot cells. The next-prime endpoint test is v≤A+1 using the old total. This is the same deficit envelope as in [the exact last-hole formula](https://github.com/eliottcassidy2000/math/blob/318c73e128ab7c7c03836aa1eb830653570eafb1/research/gilbreath-anchored-reset-exact-last-hole-and-height-envelope.md).

For a single append, there is also a precise cooling rule: if the first binary stretch is entered at height v≥2, the carry subtracts one at each old 1 and stays put at each old 0 until the (v−1)-st old 1, which is exactly where the carry first reaches 1. If no such 1 occurs in the stretch, it cannot yet be packed. This identifies what a future uniform parity-run estimate has to control.

## Finite cross-check and operation census

Through the actual prime **249,989**, append depth 22,043, both reset conditions and the actual wall height pass. The last right-edge half-height larger than 1 was never farther than 64 interior entries from the prime end. The update used 7,557,336 32-cell binary words and 1,079,109 scalar interior folds, so 99.56% of processed old interior cells used the packed rule. This counts exact block operations, not a measured wall-clock speedup. A much larger range for the two reset conditions was already checked by [the short-suffix scalar audit](https://github.com/eliottcassidy2000/math/blob/85ced30a1e361b5927bc18aa76ae541a4c446c71/research/gilbreath-terminal-reset-short-suffix-audit-through-two-million.md); the packed pass is a different verification method.

```js

function audit(n){
let C=new Uint8Array(n+1), W=new Int32Array(1+(n>>5)),A=new Int32Array(n);
for(let p=2;p*p<=n;p++)if(!C[p])for(let q=p*p;q<=n;q+=p) C[q]=1;
let p=3,d=1,t=0,S=0,B=0,peak=0,words=0,scalar=0;
for(let q=5;q<=n;q+=2)if(!C[q]){
 let v=(q-p)/2;if(v>S+1||B>S+1)throw Error('reset at '+q);
 let u=0,s=0,b=0,j=0;
 for(;j<d-1;){
   if(j>=t&&v<=1&&(j&31)===0&&j+32<=d-1){
     let x=W[j>>>5];x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;
     let z=(x<<1)^(-v);W[j>>>5]=z;v^=x>>>31;
     z-=((z>>>1)&0x55555555);z=(z&0x33333333)+((z>>>2)&0x33333333);
     s+=(((z+(z>>>4))&0x0f0f0f0f)*0x01010101)>>>24;j+=32;words++;
   }else{
     const m=1<<(j&31),h=j<t?A[j]:+(!!(W[j>>>5]&m));
     A[j]=v;W[j>>>5]=(W[j>>>5]&~m)|((v&1)<<(j&31));
     if(v>1){u=j+1;b=Math.max(b,s+2*v);}s+=v;v=Math.abs(v-h);j++;scalar++;
   }
 }
 if(v>1)throw Error('wall at '+q);
 const m=1<<(j&31);W[j>>>5]=(W[j>>>5]&~m)|(v<<(j&31));
 p=q;d++;t=u;B=b;S=s+v;peak=Math.max(peak,t);
}
return {p,d,peak,words,scalar};
}
const r=audit(250000);
if(r.p!==249989||r.d!==22043||r.peak!==64||r.words!==7557336||r.scalar!==1079109)throw Error('census');
console.log(r);
```

## Extended packed pass

The same state update independently passes through **1,999,993** (append depth **148,932**). The largest observed hot index is **112**, first reached at the prime 1,896,871. The census processes 346,331,455 packed words and 7,540,355 scalar interior folds, so 99.93% of all old interior cells use the packed update. In an independent scalar state cross-check through 29,989 each packed right-edge cell, not just the final apex, matched its raw integer value.

To reproduce the extended count, change the argument to `audit(2000000)` and replace the assertion with `r.p===1999993 && r.d===148932 && r.peak===112 && r.words===346331455 && r.scalar===7540355`. The terminal cutoff agrees with the prior scalar audit. The 112 and 99.93% are properties of this finite run only.
