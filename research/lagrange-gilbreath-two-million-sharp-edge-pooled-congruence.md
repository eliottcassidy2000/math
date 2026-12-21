# One pooled congruence certifies the sharp two-million Gilbreath edge

**FINITE-EXACT with the existing empirical row caps.** At the edge ending at 20,831,761, [Cauchy's exact named-height grid](https://github.com/eliottcassidy2000/math/blob/cd819b077f2dc5417fe7111fa09c5b3ac1c7e30c/research/cauchy-gilbreath-two-million-sharp-edge-two-magnitude-marks.md) gives the full test for keeping only the observed parities plus information about a=d[151], b=d[156]. The observed values are (6,1). A single pooled Boolean answer suffices:

> Check whether **3a+b ≡ 19 mod 20**.

The observed answer is yes. Under the named parities let A=a/2∈{0,…,6} and B=(b−1)/2∈{0,1,2}. The check is 3A+B≡9 mod 10. Its yes-fiber is just (a,b)=(6,1),(12,3), and both states pass the full suffix test. Unlike checking both named quantities separately, the predicate deliberately allows a second coarse state. It is one report, not one physical raw-gap observation or a claim that it is cheaper to compute.

**Sharp in a specified pooling model.** For a pooled congruence on (A,B), with arbitrary integer coefficients and residue set to the observed residue, 10 is the least positive modulus that works. The replay enumerates all coefficient pairs in the respective residue rings; the bad grid cells are all genuinely reachable in the cap model, as checked by the upstream forward/backward replay (each of the 21 fixed pairs has finite minimum mass). In contrast no single affine inequality can work on these two heights: the bad cells (4,1) and (8,1) have the observed (6,1) as midpoint, so at least one belongs to any halfspace containing (6,1). This is the distinction between a single ordered comparison and one modularly pooled comparison. It does not contradict the two *single-driver* mark optimum.

```js
const good=new Set(["4,3","6,1","6,3","8,3","12,3"]);
const G=Array.from({length:7},(_,a)=>Array.from({length:3},(_,b)=>[a,b])).flat();
const fiber=(m,u,v)=>G.filter(([a,b])=>(u*(a-3)+v*b)%m===0);
const win=(m,u,v)=>fiber(m,u,v).every(([a,b])=>good.has([2*a,2*b+1].join()));
for(let m=1;m<10;m++)for(let u=0;u<m;u++)for(let v=0;v<m;v++)
 if(win(m,u,v))throw Error("smaller modulus");
if(!win(10,3,1)||JSON.stringify(fiber(10,3,1))!=="[[3,0],[6,1]]")throw Error("fiber");
```

Finite cap input and exact names are unchanged. No new prime renewal bound is asserted.
