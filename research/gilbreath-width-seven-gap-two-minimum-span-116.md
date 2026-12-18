# Exact least strict span for a width-seven apex separation of two

[Euler's finite census](https://github.com/eliottcassidy2000/math/blob/c7118e8c263bdbc4f2529b433fe2e1cd8f7d6767/research/gilbreath-width-seven-strict-span-113.md) gives least strict span 113 for a magnitude collision without specifying the separation. The [smallest possible nonzero separation](https://github.com/eliottcassidy2000/math/blob/adc6427489804e47a19f6d3db3e976a3c380de8a/research/gilbreath-width-seven-minimal-apex-separation-and-first-moment-parity.md) is two because the first moment fixes parity at width seven. These two optimizations are not attained together at span 113.

**The least span for separation two is 116.** Precisely two unordered pairs attain it, reflections of each other. The first is
```
0,13,32,35,58,66,101,116 → 3
0,13,30,38,56,67,101,116 → 1.
```
The pinned gaps and full sign tape agree, and the full offset moments are (421,33795,3151645). Reflection sends each x to 116−x and reverses order. Both minimal pairs are blocked at prime 3; this is not an actual-prime witness. Compare [Hadamard's larger wheel-admissible minimum](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md), where wheel feasibility is imposed as a separate condition.

## Finite exhaustion

Use Euler's [pinned tetrahedral search](https://github.com/eliottcassidy2000/math/blob/1c73adabfe2f2cdae841547e587e6f942d42d2af/research/gilbreath_width7_tetrahedral_census.js), replacing the acceptance test a≠b by |a−b|=2. For a free quartet x with sum s, the centered coordinates 4x−s are sorted and sum to zero; they take the unique form
```
(-a-b-c, -a+b+c, a-b+c, a+b-c),
a>b>|c|,   a≡b≡c mod 2.
```
Here a+b is half the centered spread, at most 2(H−4) in a board of span at most H. Equality of centered second and third moments is equality of a²+b²+c² and abc. Equality of the common coordinate residue modulo 4 is necessary and sufficient to give the two centered quartets a common sum after lifting to integers. The interior tape comparison is a valid preliminary test because all those entries are literally a subtriangle of the full tape. With a shared global translation and the three endpoint pins, the loops enumerate all lifts up to H, using monotone pruning only after seeing an accepted pair. This rules out every smaller span. As a cross-check, sweeping the last gap by simultaneous affine sign intervals, instead of evaluating each last gap, produced the same two minimizers.

## All histogram moduli, not just first digits

The quartic root polynomials for the first minimizing pair have equal nonconstant coefficients and constant-term difference of magnitude 10080, and reflection preserves the magnitude. Equality of residue multisets modulo q gives equality of their product modulo q, so q must divide 10080. Checking only its positive divisors gives the exact list **1,2,3,4,5,7**. In particular the same pair passes moduli 2 and 3 separately but fails modulus 6. This is not in conflict with failure of *admissibility* at 3: that failure concerns completeness of a shared histogram, not agreement of the two histograms.

```js
// Run with node. Cumulative offsets measure gaps, or half-gaps for odd primes.
function census(H, strict) {
  function signTape(x) {
    let a=x.slice(1).map((v,i)=>v-x[i]), s="";
    while(a.length>1) a=a.slice(1).map((v,i)=>{
      const d=v-a[i]; s+=d<0?"-":d?"+":"0"; return Math.abs(d);
    });
    return [s,a[0]];
  }
  let min=H+1, out=[];
  const fibers=new Map;
  for(let a=2;a<2*H;a++)
    for(let b=2-a%2;b<a && a+b<=2*(H-4);b+=2)
      for(let c=2-b;c<b;c+=2) {
        const u=[-a-b-c,-a+b+c,a-b+c,a+b-c];
        const sign=signTape(u)[0];
        if(strict&&sign.includes("0")) continue;
        const key=[a*a+b*b+c*c,a*b*c,(u[0]%4+4)%4,sign].join();
        if(!fibers.has(key)) fibers.set(key,[]);
        const fiber=fibers.get(key);
        for(const v of fiber) {
          const L=Math.min(u[0],v[0]), R=Math.max(u[3],v[3]), D=(R-L)/4;
          for(let j=2;j+D+2<=Math.min(min,H);j++)
            for(let x=1;x<j;x++)
              for(let y=j+D+1;y<Math.min(min,H+1);y++) {
                const A=[0,x,...u.map(z=>j+(z-L)/4),y], B=[0,x,...v.map(z=>j+(z-L)/4),y];
                for(let S=y+1;S<=Math.min(min,H);S++) {
                  A[7]=B[7]=S;
                  const [s,a]=signTape(A),[t,b]=signTape(B);
                  if(s!==t||Math.abs(a-b)!==2||(strict&&s.includes("0"))) continue;
                  if(S<min) {min=S;out=[];}
                  out.push([A.slice(),B.slice(),s,a,b]);
                }
              }
        }
        fiber.push(u);
      }
  return [min,out];
}

const r=census(116,true);
if(r[0]!==116||r[1].length!==2)throw Error(JSON.stringify(r));
const [A,B]=r[1][0];
if(r[1].some(z=>Math.min(z[3],z[4])!==1||Math.max(z[3],z[4])!==3))throw Error("apices");
const prod=x=>x.slice(2,6).reduce((v,z)=>v*z,1);
const C=Math.abs(prod(A)-prod(B));
const close=(X,q)=>X.map(z=>z%q).sort((a,b)=>a-b).join();
const moduli=[];
for(let q=1;q<=C;q++)if(C%q===0&&close(A,q)===close(B,q))moduli.push(q);
if(C!==10080||moduli.join()!=="1,2,3,4,5,7")throw Error([C,moduli]);
console.log(r);
```
