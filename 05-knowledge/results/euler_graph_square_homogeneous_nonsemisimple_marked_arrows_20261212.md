# Prescribed arrows outside the socle for homogeneous nonsemisimple targets

The [socle arrow theorem](shannon_graph_square_nonsemisimple_socle_arrow_20261212.md) handles arbitrary chain lengths when both marks are in the kernel of the nilpotent part. Here is a different all-mark case: on a corrected primary, the nilpotent part N has b chains, **all of one length L>=2**. Over its coefficient field K of size q, subtract the scalar square root from the desired arrow, so the marked equation is T p=z with T²=N. The result below includes primitive inputs and applies outside the socle.

An unmarked alternating symplectic root exists exactly when 4 divides b. It then has a unique shape, b/2 chains of length 2L: any odd root chain would give two different nonzero lengths in N, so is forbidden. Let W be the ratio of the symplectic centralizers of N and that root shape, hence the number of unmarked roots. Use the [paired-chain centralizer formula](hadamard_alternating_square_zero_root_fibers_centralizer_20261212.md) over K to evaluate W.

## Mark test and exact counts

View the space as free rank b over R=K[t]/(t^L), with N multiplication by t. Denote its symplectic pairing over R by Omega_R. For p≠0 put r=valuation(p), d=L-r, and write p=t^r p0 with p0 primitive over R_d=K[t]/(t^d). If p=0, there are W roots for z=0 and none otherwise.

* **Equal valuation:** z=t^r z0 with z0 primitive over R_d. The reductions of p0,z0 mod t must be independent, and Omega_R(p0,z0)=0 in R_d. If these pass, the number is
      W * (q^(b/2)-1) q^(b/2)
        / [(q^b-1)(q^(b-1)-q) q^((b-1)(d-1))].
* **Rise by one:** d>=2 and z=t^(r+1) z1 with z1 primitive over R_(d-1). Require independence of p0,z1 mod t and Omega_R(p0,z1)=0 in R_(d-1). The passing count is
      W * (q^(b/2)-1)
        / [(q^b-1)(q^(b-1)-q) q^((b-1)(d-2))].
* **Killed input:** z=0 is allowed only for d=1, and gives
      W * (q^(b/2)-1)/(q^b-1).
* Everything else has zero roots.

For b=4,L=2 over F2, W=240. For a primitive input, a prescribed allowed equal-valuation arrow has four roots; a prescribed allowed valuation rise has eight. For a socle input the equal-valuation count is 32 and the killed-input count is 48. The input staying at a valuation or rising reads the next integral nilpotent digit, not just the socle pairing.

## Proof

Build the R-valued form from the K-valued symplectic form B by
    Omega_R(x,y)=sum_(i=0..L-1) t^(L-1-i) B(x,N^i y).
All these moment forms are alternating. The resulting form is R-bilinear, alternating, and nondegenerate already modulo t, since the homogeneous module identifies nonzero primitive vectors with nonzero N^(L-1)x. Its isometry group is exactly the commuting symplectic group of N. A standard candidate root is T0(x,y)=(t y,x) on two free halves of dimension b/2, with Omega_R((x,y),(u,v))=omega(x,v)+omega(y,u) for a symplectic form omega on one half. T0 is alternating self-adjoint.

For a primitive p0, if its first half is nonzero modulo t, T0p0 is primitive and its leading vector is independent of p0. Their pairing is zero. Otherwise the second half is primitive and T0p0=t z1, with z1 primitive and independent of p0 modulo t, and T0 z1=p0 modulo t^(d-1). This gives exactly the rising test, including its saturated zero case for d=1. These conditions are sufficient by symplectic transport: primitive independent isotropic vectors over R_d extend to a symplectic basis (choose duals using independence mod t, clear their pairings, and split off the resulting hyperbolic summand). For the rising case lift z1 from R_(d-1) to R_d and clear the last pairing digit using primitivity of p0. Then transport the ordered pair from a standard model where T0 z1=p0 and T0 p0=t z1. Reduction of the symplectic group modulo any t^d is surjective by lifting symplectic bases: lift each hyperbolic pair, correct its unit pairing, and use its orthogonal complement for the next pair. Thus the physical marks can be transported over R, not merely at the truncated level.

Finally, the centralizer of N is transitive on each of the marked pair types just described. For a representative root T0, at equal valuations exactly q^(b(d-1)) (q^(b/2)-1) q^(b/2) choices of p0 pass and determine z0. The orbit of possible pairs has (q^b-1) q^(b(d-1)) choices of primitive p0 and (q^(b-1)-q) q^((b-1)(d-1)) choices of z0. The rising numerator instead has q^(b(d-1)) (q^(b/2)-1) choices of p0, and the second orbit factor uses R_(d-1), lowering the exponent d-1 to d-2. At the saturated case only the primitive input over K is recorded. Divide each pair count by its orbit size and multiply by W.

## Small exact orbit replay

For the displayed L=2,b=4 example, conjugation by constant symplectic transvections and transvections with coefficient t already generates all 240 roots (matching the upper count from the centralizers). In the code the high four bits are the t coefficients.

```js
const answer=(()=>{

const id=Array.from({length:8},(_,i)=>1<<i);
const ap=(A,x)=>A.reduce((a,v,i)=>a^((x>>i&1)?v:0),0);
const pi=x=>{let a=0;while(x){a^=1;x&=x-1;}return a;};
const rev=x=>((x&1)<<3)|((x&2)<<1)|((x&4)>>1)|((x&8)>>3);
const gens=[];
for(let v=1;v<16;v++)for(let t=0;t<=1;t++)gens.push(id.map(x=>{
 const lo=pi((x&15)&rev(v)),hi=pi((x>>4)&rev(v));
 return x^(t?(lo?v<<4:0):((lo?v:0)|(hi?v<<4:0)));
}));
const T=id.map(x=>(((x&12)>>2)<<4)|((x&3)<<2)|((x&48)<<2));
const key=x=>x.join();
const known=new Set([key(T)]),queue=[T];
for(let i=0;i<queue.length;i++)for(const g of gens){const H=g.map(x=>ap(g,ap(queue[i],x))),k=key(H);if(!known.has(k)){known.add(k);queue.push(H);}}
const how=(x,y)=>queue.filter(g=>ap(g,x)===y).length;
return [queue.length,how(1,4),how(1,64),how(16,64),how(16,0)];
})();
if(String(answer)!=="240,4,8,32,48")throw Error(String(answer));
console.log(answer);
```
