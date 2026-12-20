# A quadratic rank screen for tall Gilbreath plateau counters

The [dyadic plateau dictionary](https://github.com/eliottcassidy2000/math/blob/236f58921fddce14a4c77103f77483c1b8955b22/research/euclid-gilbreath-dyadic-plateau-two-tall-sparse-counter-fibers.md) sends the left live register A to the right register by the transpose of subset zeta. [Sparse counter fibers](https://github.com/eliottcassidy2000/math/blob/91ef7be6ff0566ab8ed2a5a0723e16643aa222e5/research/erdos-gilbreath-dyadic-plateau-sparse-two-counter-fibers.md) use the number of occupied left addresses. There is a different compression for dense left registers: control the **codimensions** of the occupied addresses instead of their number.

## Exact rank and sign

Label the plateau by the subsets of an m-set. Suppose every occupied left address S omits at most two coordinates. Use right variables x_i marking membership in a right address. Its live bit is
`Q(x) = XOR_{S occupied} prod_{i not in S}(1+x_i)`,
a quadratic polynomial over F2. In particular the right counter H is the weight of Q on the Boolean cube.

Put B(u,v)=Q(u+v)+Q(u)+Q(v)+Q(0), and let its rank be 2r. Write q(x)=Q(x)+Q(0). If q is nonzero on the radical of B, H is exactly 2^(m−1): translating by a radical vector with q=1 pairs live and dead states. Otherwise choose a symplectic basis (e_i,f_i) for the quotient by the radical. Put e=Q(0)+sum_i q(e_i)q(f_i) mod 2. Each pair contributes Walsh sum 2 or −2 according to its two linear coefficients, and the radical multiplies it by 2^(m−2r). Thus
`H = (2^m - (-1)^e 2^(m-r))/2`.
This computes the exact counter by binary elimination without enumerating the right live bits. If only the rank is known, the three candidate counts already constrain the exit obtained by applying the two integer fold counters. For a plateau of 16 cells the full right-count menu is {0,4,6,8,10,12,16}, rather than all integers of even parity. Every listed count is realized by a quadratic (two hyperbolic planes, one, or none, with a constant or a radical linear term as needed).

The rank screen and the sparse-count screen are different. As an actual-prime test of the latter beyond two bits, take the consecutive primes starting at 949939 and ending at 950029. The first normalized difference row is `3 | 1,1,0,0,1,1,1,1 | 4`. The left count is three and the right count odd. A right count of one is impossible by the one-bit fiber in reverse (three is not a power of two). Every remaining odd count gives apex 1, but a free odd count admits false height 3. This example uses the sparse alternative, not the quadratic support promise. Both methods price a known seam and do not force plateaux or bound the infinite Gilbreath wall.

## Finite replay

```js
const S=new Set;
for(let a=0;a<2048;a++){
 const mons=[1];for(let i=0;i<4;i++)mons.push(0);
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)mons.push(0);
 let h=0;
 for(let x=0;x<16;x++){
  for(let i=0;i<4;i++)mons[i+1]=(x>>i)&1;
  let k=5;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)mons[k++]=mons[i+1]&mons[j+1];
  let y=0;for(let i=0;i<11;i++)if((a>>i)&1)y^=mons[i];h+=y;
 }
 S.add(h);
}
if([...S].sort((a,b)=>a-b).join()!=="0,4,6,8,10,12,16")throw Error("quadratic menu");
const is=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true};
const p=Array.from({length:91},(_,i)=>949939+i).filter(is);
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const a=D(p.slice(1).map((x,i)=>(x-p[i])/2)), b=a.slice(1,-1);
const live=b=>{let k=0;for(;b.length;b=D(b))k+=b[0];return k};
if(a.join()!=="3,1,1,0,0,1,1,1,1,4"||live(b)!==3||live([...b].reverse())!==3)throw Error("prime plateau");
function fold(x,n){while(n--)x=Math.abs(x-1);return x}
for(const n of [3,5,7])if(Math.abs(fold(3,3)-fold(4,n))!==1)throw Error("sparse apex");
if(Math.abs(fold(3,3)-fold(4,1))!==3)throw Error("parity counterexample");
```
