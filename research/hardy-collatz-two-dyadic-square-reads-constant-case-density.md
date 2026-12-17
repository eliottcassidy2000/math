# A constant-case formula for two dyadic square reads

The [depth-(h+3) cell census](https://github.com/eliottcassidy2000/math/blob/18f220f3ba06461d9726274b48a5cfa3e0e03797/research/collatz-dyadic-common-square-density-sharp-root-separation.md) gives exact common-square density for any bank. When there are **two** affine reads it can be evaluated with just **one geometric term and at most four exceptional terms**, regardless of the separation depth h. This applies on a full uniform dyadic disk after shifting and scaling the parameter. In particular it can be used after a [compatible fixed-tape ternary legality filter](https://github.com/eliottcassidy2000/math/blob/7eb90d4f49ad8a01928ad0c0f0fac3afad2d4fca/research/collatz-fixed-tape-terminal-density-survives-ternary-legality.md) if both reads are on the same such disk.

Write the reads as `2^A a x` and `2^B b(x−δ)`, with odd units a,b. Reduce A and B modulo 2 and a,b modulo 8. If δ=0, the result is 1/6 when both slope square classes agree and zero otherwise. If δ≠0, write δ=2^h d with d odd. Use:

1. **Shallow annuli:** They contribute only if a=b and A=B. Add the geometric sum of `2^(−v−3)` for v≡A mod2, 0≤v≤h−3.
2. **Last annuli:** For v=h−2,h−1 with v≥0, add `2^(−v−3)` precisely when v≡A≡B mod2 and `b(a−d·2^(h−v))=1 mod8`.
3. **Root balls:** Define `R(z,u,S)` for even z mod8. If z=0 it is 1/6 or 1/12 as h+3+S is even or odd. If z=4 it is 1/4 when h+2+S is even and zero otherwise. If z=2 or 6 it is 1/2 when h+1+S is even and `uz/2=1 mod4`, and zero otherwise. Add `2^(−h−3)R(d+b,a,A)` if h+B is even. Add `2^(−h−3)R(a−d,b,B)` if h+A is even.

For v<h the two valuations both equal v, and the first square read pins the scaled odd unit to a, since each odd residue is its own inverse mod8. Below h−2 the subtraction δ leaves that unit unchanged, accounting for the geometric tail. At depth h, (x/2^h) is either even (near root 0) or differs from d by an even number (near root δ). The farther square read pins this even displacement to a single class mod8 and fixes its own valuation to h plus the slope valuation. The nearer read then requires the conditional probability R on that class. The two root cases and all annuli are disjoint. Thus the result sums actual common pass regions, not two marginal probabilities.

For example, x and x−1 pass together with probability 1/96, x and x−2 never do, and x and x−8 pass with probability 1/8, although each separate read always has density 1/6. On any wider tape model, integrality, freshness and actual integer squarehood remain separate.

## Replay

The check compares the constant-case formula with exhaustive weighted cells in 5,120 parameter combinations, including both slope parities and separation depths 0 through 9.

```js

const mod=(x,n)=>(x%n+n)%n;
function mass(a,b,A,B,delta){
 if(!delta)return mod(a-b,8)===0&&A===B?1/6:0;
 let h=0,d=delta;while(d%2===0){h++;d/=2;}
 let t=0;
 if(A===B){
  if(a===b&&h-3>=A){let N=Math.floor((h-3-A)/2)+1;t+=2**(-A-3)*(1-4**(-N))/(1-1/4);}
  for(let v=Math.max(0,h-2);v<h;v++)if(v%2===A&&mod(b*(a-d*2**(h-v)),8)===1)t+=2**(-v-3);
 }
 function near(z,u,A){
   z=mod(z,8);
   if(!z)return (h+3+A)%2?1/12:1/6;
   if(z===4)return (h+2+A)%2?0:1/4;
   return (h+1+A)%2||mod(u*z/2,4)!==1?0:1/2;
 }
 if((h+B)%2===0)t+=2**(-h-3)*near(d+b,a,A);
 if((h+A)%2===0)t+=2**(-h-3)*near(a-d,b,B);
 return t;
}
function ref(a,b,A,B,d){
 let h=0,k=d;while(k%2===0){h++;k/=2;}const m=h+3,N=2**m;
 function one(z,u,S){z=mod(z,N);if(!z)return (m+S)%2?1/12:1/6;
 let v=0;while(z%2===0){z/=2;v++;}
 let t=Math.min(3,m-v);return (v+S)%2||mod(u*z,2**t)!==1?0:2**(t-3);
 }
 let r=0;for(let x=0;x<N;x++)r+=one(x,a,A)*one(x-d,b,B);return r/N;
}
let n=0;
for(let h=0;h<=9;h++)for(let v of [-7,-5,-3,-1,1,3,5,7])for(let a of [1,3,5,7])for(let b of [1,3,5,7])for(let A of [0,1])for(let B of [0,1]){
 const d=v*2**h;if(Math.abs(mass(a,b,A,B,d)-ref(a,b,A,B,d))>1e-14)throw Error([a,b,A,B,d]);n++;
}
console.log([n,mass(1,1,0,0,1),mass(1,1,0,0,2),mass(1,1,0,0,8)]);

```
