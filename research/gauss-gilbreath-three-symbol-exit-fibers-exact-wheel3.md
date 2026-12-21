# Exact three-symbol exit fibers after enforcing the mod-3 wheel

[Cauchy’s unrestricted binomial fiber](https://github.com/eliottcassidy2000/math/blob/89c1daaa56d0df65918fe262212eba3618a3a272/research/cauchy-gilbreath-three-symbol-exit-fibers-sharp-binomial.md) leaves 1 and 3 free after a leading half-gap 2. Imposing actual wheel survival at every marked point changes the exponential base from 2 to **4^(1/5)** and gives an exact weighted-composition formula for the maximum span-pinned fiber.

Let the raw half-gaps be 1,2,3. At a fixed start x>3, require x and every marked point to be nonzero mod 3. Fix total span and all prefix apices. Define F(0)=1 and
~~~
F(n)=max_(1≤u≤n) max(1,u−1) F(n−u).
~~~
The maximum over fibers of n half-gaps is **F(n)** if x≡1 mod3 and **F(n−1)** if x≡2. For n≥17, F(n+5)=4F(n), with base F(17..21)=108,144,192,256,324.

## Full fiber classification and the wheel

The parity of the prefix apices recovers the positions of all 2s by the invertible binary Pascal transform. The odd prefix before the first 2 is recovered exactly: subtract 1 and divide by 2, then invert its binary Pascal register. After the first 2, every later apex is binary. Indeed subtract 1 from the original values, leaving values in {0,1,2}, without changing positive-depth differences. A height-2 apex can only arise when every original value is 0 or 2, by propagating the extreme backwards through the triangle. The original 2 becomes a 1, excluding that possibility. Hence all the later apices are determined entirely by the known parity positions. This proves an exact classification: the only free bits are choices of 1 or 3 after the first 2, restricted by the span and by the wheel. No-2 words have singleton fibers.

Since we are stepping by *twice* the half-gap, a 1 changes residue 2→1, a 2 changes 1→2, and a 3 leaves the residue fixed. Between consecutive 2s there must therefore be exactly one 1. In any such odd block of length t, the wheel leaves precisely t choices. After the final 2 there may be no 1 or exactly one; the pinned span fixes that choice, and the larger fiber has max(1,t) possibilities. For a start in residue 1, the shortest lead to the first 2 is empty; for residue 2 it is one gap of symbol 1. Any longer initial part consumes length and has no choices.

Charge each interior odd block together with its following 2 a cost u=t+1; charge the terminal block its length plus the initial 2 in the same way. Its factor is max(1,u−1). The total cost is n minus the initial lead, so monotonicity of F and the shortest leads give exactly the claimed bounds. Every such composition (taking a part of length one only at the end if needed) can be realized by choosing the positions of the 1s independently. An optimum at n≥3 never contains a part below three: absorbing it into another part gives a strictly larger product.

## The eventual factor four

A part u≥8 is improved by splitting it into 5 and u−5; a part 7 ties 3+4. So an optimal representative uses only 3,4,5,6. This gives a four-term recurrence from n≥8. Verify F(n)=4F(n−5) at n=22,...,27, then propagate it by the recurrence. Equivalently the period is already present for the five base residues starting at 17. The maximizing blocks thus grow on the integer-break scale 4^(1/5), not the unrestricted binomial scale.

This is wheel survival of each marked point only, not adjacency or a prime-tape result. It measures how a single local arithmetic guard cuts a whole binary fiber down to a product of named interval choices.

```js
function L(a){let p=a.slice(),t=[p[0]];while(p.length>1){p=p.slice(1).map((x,i)=>Math.abs(x-p[i]));t.push(p[0]);}return t.join(",");}
const F=[1n];for(let n=1;n<=60;n++){let b=0n;for(let a=1;a<=n;a++)b=b>BigInt(Math.max(1,a-1))*F[n-a]?b:BigInt(Math.max(1,a-1))*F[n-a];F.push(b);}
if(F.slice(17,22).join()!=="108,144,192,256,324")throw Error("base");
for(let n=22;n<=60;n++)if(F[n]!==4n*F[n-5])throw Error("period");
for(let r=1;r<=2;r++)for(let n=1;n<=11;n++){
 let M=new Map,A=[];
 function go(s,z){if(A.length===n){const key=s+":"+L(A);M.set(key,(M.get(key)??0)+1);return;}
 for(let g=1;g<=3;g++){const w=(z+2*g)%3;if(!w)continue;A.push(g);go(s+g,w);A.pop();}}
 go(0,r);
 if(BigInt(Math.max(...M.values()))!==F[n-r+1])throw Error(JSON.stringify({r,n}));
}
console.log("checked");
```
