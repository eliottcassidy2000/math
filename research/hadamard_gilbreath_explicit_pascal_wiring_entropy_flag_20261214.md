# An explicit two-operation Pascal wiring for all guarded widths

The [simultaneous wiring theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/45f8d65cfefa82d3f3418c5b1386b691d25e15c9) used finite search and a local lemma. For every P=2^n≥16 there is one closed formula: rotate the n binary address bits left by one, then XOR with 2. For P=8 use the output table (0,2,4,1,7,5,3,6). Every shape here is S(b)={j:j is a submask of b}, with 1≤b<P/2. The resulting permutation π never maps a translate of S(b) modulo P to another translate of the same S(b).

**The bit-order test.** Take X uniform on an input translate of S(b). Write X_i for bit i from least to most significant. The conditional entropy H(X_i | X_0,…,X_(i−1)), measured in bits, is exactly b_i: on every low-bit prefix the input before translation has a prescribed prefix (translation is a bijection modulo 2^i), followed by a fixed bit or an unbiased free bit. This also holds for any output translate of S(b).

After the rotation and the fixed XOR, output bit 0 is the old most significant bit, and later conditional entropies are H(X_(i−1) | X_(n−1), X_0,…,X_(i−2)). Conditioning cannot increase entropy, so equality of shapes forces b_i≤b_(i−1) for 1≤i<n. Since b≠0 and b_(n−1)=0, the only possible failures are b=2^k−1, corresponding to cyclic intervals of length L=2^k.

**Check the surviving intervals exactly.** The target least significant bit is unbiased. Hence the input interval has equal parts in the two halves of the address space. As L≤P/2, it is centered at one of the two seams, 0 or P/2. Its rotated image lies in the two end blocks [0,L−1] and [P−L,P−1], occupying every other address in each. For L≥4, XOR 2 preserves both end blocks and preserves parity within each. So the resulting set has no run of three consecutive cyclic addresses (inside a block the occupied addresses alternate, and a run can cross only one block boundary), ruling out an interval of length L. For L=2 the two possible input pairs give output pairs {P−3,2} and {P−4,3}; their smaller cyclic distances are 5 and 7 for P≥16, not 1. The P=8 table is checked exhaustively.

The closed formula works simultaneously for all guarded widths in the original translate test. It gives the same six-contact guarantee in the identity-plus-wiring construction without searching a new permutation as the power-of-two block grows. This is not a claim about actual prime-gap contacts.

## Replay (Node.js)

```js
function check(P,f){
 for(let b=1;b<P/2;b++){
  const S=[];for(let x=b;;x=(x-1)&b){S.push(x);if(!x)break}
  const key=a=>a.sort((u,v)=>u-v).join(',');
  const C=new Set(Array.from({length:P},(_,t)=>key(S.map(x=>(x+t)%P))));
  for(let t=0;t<P;t++)if(C.has(key(S.map(x=>f[(x+t)%P]))))return false;
 }return true
}
function checkSmall(){
 const x=Array.from({length:8},(_,i)=>i);
 function go(k){if(k===8)return check(8,x)?x.slice():null;
  for(let i=k;i<8;i++){[x[i],x[k]]=[x[k],x[i]];const v=go(k+1);if(v)return v;[x[i],x[k]]=[x[k],x[i]];}
  return null
 }return go(0)
}
console.log(checkSmall());
for(const P of [16,32,64,128,256,512]){if(!check(P,Array.from({length:P},(_,x)=>(2*x%P+Math.floor(2*x/P))^2)))throw Error(P);console.log(P);}
```
