# Rule 30: the exact joint rank table for two strip walls and the ring

This joins [Hardy's strip/ring count](https://github.com/eliottcassidy2000/math/commit/eba32f41da5679b85b7615ff9482e451bc24ef32), [the paired-wall law](https://github.com/eliottcassidy2000/math/commit/c339a280d43477e013208e0859de90ab947ac128), and [Parmenides's forbidden rank triple](https://app.slack.com/archives/C0CR5PHT4LR/p1797043471662819). These are Boolean Jacobians for a single update, not global invertibility or asymptotic claims about the single-seed orbit.

Let a,b be the full-rank indicators for the strip with right wall 0 and 1, and s be the *singularity* indicator for the same labeled word on a ring. Put j=a+2b+4s. The generating functions below count all labeled words of width w≥3, with exponent w−3. Write D=1−z−2z³, E=D(1+z)(1−z³).

| j | Numerator | Denominator |
|---|---|---|
| 0 | 1+z+4z²−6z³−2z⁵+4z⁶ | (1−2z)(1−z³)D |
| 1 | 1+2z+3z²−z³−3z⁴−4z⁵ | E |
| 2 | 2+2z²−z³−z⁴−2z⁵−2z⁶ | E |
| 3 | 0 | 1 |
| 4 | 1+z | (1−z³)D |
| 5 | 1+4z+3z²+z³−3z⁴−2z⁵−2z⁶ | E |
| 6 | 2z+z³−z⁴ | E |
| 7 | 2+2z² | D |

In particular, among inputs whose **ring** Jacobian is singular, an adaptive choice of either wall restores invertibility on asymptotically **77.465%** of inputs. Both walls work on **30.373%** of the singular inputs. In the opposite conditional direction, about **65.817%** of the words rescued by a wall have a singular ring. Thus the rare strip successes do not resemble independently sampled ring inputs. At width six the eight counts are 31,4,5,0,5,8,3,8.

## Transfer and exact verification

The backward kernel step is M(x,y)=[[1+y,1+x],[1,0]] over F₂. Retain the first bit f, the most recent bit y, and the product Q of all adjacent steps read so far. Initially Q=I and f=y is either bit. Appending z takes (f,y,Q) to (f,z,QM(y,z)). On completion the wall tests read the first entry of QM(y,0) or QM(y,1); the ring is singular iff det(QM(y,f)−I)=0. If both wall tests pass, the first row of Q is (0,1); after closing, the first row is (1,0), giving a zero row after subtracting I. This recovers the forbidden triple directly.

The reachable transition graph has 41 states (literal closure in the replay). Multiplying any output generating function by its proposed denominator gives a numerator once the coefficients after its degree vanish. The checked residual coefficients, starting no earlier than the denominator degree, form a linear functional on successive vectors under the same 41-state transfer: factor out the smallest common power of the transfer in their linear combination. Checking at least 41 consecutive zero residuals therefore proves all subsequent coefficients vanish by Cayley–Hamilton. The exact replay also checks all 8,184 literal words up to width twelve by building the Jacobian flip columns and running binary elimination independently of the transfer.

For the limiting percentages, let ζ be the positive zero of D, about .5897545. Hardy's ring count has generating function singular part −z D'/D in the original width grading. The other factors of the denominators in the singular-ring rows have no pole of modulus ζ, and D has a unique dominant simple pole by primitivity of the original three-state transfer. Hence the fraction with neither wall invertible tends to ζ³(1+ζ)/[(1−ζ³)(−ζD'(ζ))], about .225349. The fraction with both tends to ζ³(2+2ζ²)/(−ζD'(ζ)), about .303727. The converse conditional percentage follows by taking the same residues in the sums of the relevant rows.

```js
const pack=(a,b,c,d)=>a+2*b+4*c+8*d;
const M=(x,y)=>pack(1^y,1^x,1,0),I=9;
function mul(A,B){const a=A&1,b=A>>1&1,c=A>>2&1,d=A>>3&1,e=B&1,f=B>>1&1,g=B>>2&1,h=B>>3&1;
 return pack((a&e)^(b&g),(a&f)^(b&h),(c&e)^(d&g),(c&f)^(d&h));}
const det=A=>((A&1)&(A>>3&1))^((A>>1&1)&(A>>2&1));
let Z=new Map([[I,1n],[I|16|32,1n]]), rows=[], used=new Set(Z.keys());
for(let w=1;w<=60;w++){
 const out=Array(8).fill(0n),N=new Map;
 for(const [p,k] of Z){let f=p>>5&1,y=p>>4&1,Q=p&15;
 const a=mul(Q,M(y,0))&1,b=mul(Q,M(y,1))&1,s=1^det(mul(Q,M(y,f))^I);
 out[a+2*b+4*s]+=k;
 for(let z=0;z<2;z++){let q=(f<<5)|(z<<4)|mul(Q,M(y,z));N.set(q,(N.get(q)||0n)+k);used.add(q);}
 }
 rows.push(out);Z=N;
}
const D=[1,-1,0,-2], E=[1,0,-1,-3,-2,1,2,2];
const den=[[1,-3,2,-3,7,-2,2,-4],E,E,[1],[1,-1,0,-3,1,0,2],E,E,D];
const num=[[1,1,4,-6,0,-2,4],[1,2,3,-1,-3,-4],[2,0,2,-1,-1,-2,-2],[0],
 [1,1],[1,4,3,1,-3,-2,-2],[0,2,0,1,-1],[2,0,2]];
if(used.size!==41)throw Error("state size");
for(let i=0;i<rows.length-2;i++)for(let j=0;j<8;j++){
 const c=den[j].reduce((a,b,k)=>a+(k<=i?BigInt(b)*rows[i+2-k][j]:0n),0n);
 if(c!==BigInt(num[j][i]||0))throw Error('coefficient');
}
function bit(word,i,w,r){
 if(r<2)return i<0?0:i>=w?r:word>>i&1;
 return word>>((i+w)%w)&1;
}
function step(word,w,r){let z=0;for(let i=0;i<w;i++)z|=(bit(word,i-1,w,r)^(bit(word,i,w,r)|bit(word,i+1,w,r)))<<i;return z;}
function inv(word,w,r){const y=step(word,w,r),B=Array(w).fill(0);let rank=0;
 for(let j=0;j<w;j++)for(let c=step(word^(1<<j),w,r)^y;c;){
  const i=31-Math.clz32(c);if(B[i])c^=B[i];else{B[i]=c;rank++;break;}
 }return +(rank===w);
}
let literal=0;
for(let w=3;w<=12;w++){let counts=Array(8).fill(0n);
 for(let x=0;x<1<<w;x++){counts[inv(x,w,0)+2*inv(x,w,1)+4*(1^inv(x,w,2))]++;literal++;}
 if(counts.some((c,j)=>c!==rows[w-1][j]))throw Error("literal");
}
return {states:used.size,literal,width6:rows[5].map(String)};
```
