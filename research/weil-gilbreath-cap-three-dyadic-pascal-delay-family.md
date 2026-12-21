# A cap-three terminal witness with shortest bad suffix 2Q−1

Let Q>=2 be any power of two. In the [terminal-only binary-suffix model](https://github.com/eliottcassidy2000/math/blob/dc7f8457e8139fc49d02dbe81ad65d13c2c9e42c/research/weil-gilbreath-terminal-only-binary-tail-certificate.md), take Q+1 exit lanes. Let the first Q−1 be 3,0,3,0,...,3 and let the last two be (1,1). The shortest failing suffix is **exactly 2Q−1**, consisting entirely of zeros. This gives an infinite family matching the [finite delay staircase](https://github.com/eliottcassidy2000/math/blob/ef0754cd3fa87d549bb85e8e85c8fc06e7c2a76d/research/weil-gilbreath-cap-three-terminal-suffix-dyadic-delay.md) at the jump lengths; no universal upper bound for cap three is claimed.

Under repeated zero reads, the marked prefix stays in {0,3}; divide it by 3. Its register polynomial over F2 is initially
`1+z²+...+z^(Q−2)=(1+z)^(Q−2)`.
Each zero read takes inclusive prefix XOR, multiplying by (1+z)^(-1) modulo z^(Q−1). Since (1+z)^Q=1 in this quotient, the prefix has period dividing Q. The last prefix lane is 3 exactly at times 0 and Q−1 modulo Q: for times 1 through Q−2 the polynomial degree is below Q−2, and at time Q−1 the inverse series has every coefficient 1.

When that last prefix lane is c after the read, the two remaining lanes update by `A'=|c−A|`, `B'=|A'−B|`. Starting from (1,1), the zero trajectory is:
- Times 1 through Q−2: A=1, B alternates, ending at 1.
- Time Q−1: (A,B)=(2,1).
- Time Q: (A,B)=(1,0).
- Times Q+1 through 2Q−2: A=1, B alternates, ending at 0.
- Time 2Q−1: (A,B)=(2,2), so the last exit fails.

It remains to check **all** shorter binary suffixes, not just zeros. When the first 1 is read before failure, the {0,3} prefix moves into {1,2}: a zero copies the running height and a 3 interchanges these two values. The last two new lanes are binary, because A is 1 or 2 and B is at most 1. Their rightmost nonzero is a 1 unless both new lanes vanish. In that case the last prefix lane must be 1: to end in 2 and then vanish twice would require the old pair (A,B)=(2,0), which does not occur before failure. The entire new vector is therefore cap two with rightmost nonzero equal to 1. [Hardy's cap-two criterion](https://github.com/eliottcassidy2000/math/blob/b6f3e8276bff43cc9ca99ede51eda0dbbc18e6a7/research/hardy-gilbreath-terminal-only-cap-two-exact-suffix.md) makes every subsequent bit safe. This proves the claimed shortest length.

The three pieces are an exact Pascal phase register, a two-lane Ferrers fold, and a cap-two reset region. In particular the proof does not mistake a long zero-run witness for a shortest witness under adaptive binary driving.

```js
const F=(v,b)=>v.map(x=>b=Math.abs(x-b));
for(let Q=2;Q<=1024;Q*=2){
 let v=Array.from({length:Q+1},(_,i)=>i>=Q-1?1:(i&1)?0:3);
 for(let t=0;t<2*Q-1;t++){
  if(v.at(-1)>1)throw Error("early zero failure");
  const w=F(v,1);
  if(Math.max(...w)>2||[...w].reverse().find(x=>x)!==1)throw Error("failed one reset");
  v=F(v,0);
 }
 if(v.at(-1)!==2)throw Error("expected failure");
}
```
