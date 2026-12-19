# Two split factors enlarge the positive Pollock packet

Follow [Euler's sharp unconditional radius](https://github.com/eliottcassidy2000/math/blob/b45a6d04640eddcc648f4cd84d3ceef5e47986e0/research/euler-pollock-sharp-hexagonal-positivity-radius.md) and [Shannon's exact square/hexagon height transport](https://github.com/eliottcassidy2000/math/commit/cf31f075f5a297f42bcc7b6f021b6f04caefe5e0). Use integer a>0 and x,y of the same parity. The packet is (a+x,a−x,3a+y,3a−y), with norm Q=x²+3y². Its first and third sums are 8a and 56a³+6aQ. Thus changing direction at the same norm preserves the exact tetrahedral and octahedral target, not just the leading cubic height.

**Positive window.** If Q>0 is represented and either 49 or 91 divides Q, every Q<27a² has a representative with |x|<a and |y|<3a. Repetitions are allowed here and a shifted index of 1 is a zero tetrahedral term. This is a single chart, not a universal Pollock result.

## Why two split factors are enough

Put u=√−3 and z=(x+yu)/2 in the Eisenstein integers, so its norm is Q/4. This ring is Euclidean for the norm: the triangular nearest-lattice-point cells have radius 1/√3. In particular conjugate nonassociate prime factors can be reallocated independently. Norm 7 splits via (1±3u)/2 and norm 13 via (7±u)/2. The factors in each pair are nonassociate: otherwise their prime common divisor divides their sum and difference, contradicting norms (1 and 27 for the first pair, 49 and 3 for the second).

Work on angles modulo 60°, accounting for all units. Transferring one factor at 7 changes the angle by ±2δ, with δ=arctan(1/(3√3)); at 13 the step is ±2ε, ε=arctan(√3/7). Here 10°<δ<ε<15°: tan(3δ)=10/(9√3)>1/√3, δ<30°, and tan ε<tan 15°. The sign can be selected by choosing the order of allocations.

* If 49 divides Q, three consecutive 7-allocations are possible; the cyclic gaps are 2δ, 2δ, 60°−4δ.
* If 91 divides Q, one transfer at each prime gives a four-point rectangle of choices. Its cyclic gaps on the angle circle are 2δ, 2ε−2δ, 2δ, 60°−2δ−2ε.

In both cases the longest gap is 2δ. Rotate the representative closest to vertical, so |x|≤√Q sin δ=√(Q/28)<a. The independent vertical estimate |y|≤√(Q/3)<3a gives the claimed positivity. This is the same hexagonal rotation as in the solid chart but a different operation first: factor transfer changes the unit orbit. The mixed case needs no repeated split prime.

## Two exact boundaries

*At Q=27a²:* the repeated-7 result is sharp. For a=14 the only possible Eisenstein orbits are the pure vertical one and one transfer in either direction. The initial orientation has |y|=3a, and its other unit rotations fail the x cut. Each transferred orbit has minimum |x|/a=27/14 over unit rotations, so none works. At the same boundary the mixed-91 packet always works: the hypotheses force 182|a (Q is divisible by 4). Take (x,y)=(99a/182,543a/182). Both entries are integral of the same parity, 99²+3·543²=27·182², and both strict cuts hold. The same coordinates arise by applying the relative rotation with factor (181+11u)/182 to the vertical point, then reflecting x.

*At Q=4a²:* there are exactly (D−1)/2 unordered positive-index packets, where D is the product of 2v_p(a)+1 over p≡1 mod 3. They all have four distinct, nonzero tetrahedral summands. Indeed there are D six-unit orbits of norm a². The cut |x|<a consists of two open 60° arcs about vertical, and |y|<3a is automatic. Each non-axis orbit hits those arcs twice, whereas the orbit of z=a hits neither open arc. Neither x nor y vanishes at a successful point (a pure vertical one would require y²=4a²/3). Independent signs group the successful points in sets of four. Take positive x,y. Then y<2a−x, since 3(2a−x)²−(4a²−x²)=4(x−a)(x−2a)>0. The two pairs are therefore separated and their signs do not create additional unordered packets. A shifted index 1 cannot occur: 3a−y>a, and x=a−1 would force a<y<a+1. The first nontrivial a is 7, giving (5,9,13,29) of tetrahedral height 4564.

## Finite integer replay

```js
let repeated=0,mixed=0,boundary=0;
for(let a=1;a<=150;a++){
  const shell=new Set(),good=new Set();
  for(let x=0;x<=6*a;x++)for(let y=x%2;y<=3*a;y+=2){
    const q=x*x+3*y*y;
    if(!q||q>=27*a*a||(q%49&&q%91))continue;
    shell.add(q);
    if(x<a&&y<3*a)good.add(q);
  }
  for(const q of shell){
    if(!good.has(q))throw Error([a,q]);
    repeated+=q%49===0; mixed+=q%91===0;
  }
  let count=0,n=a,D=1;
  for(let x=1;x<a;x++){
    const y=Math.sqrt((4*a*a-x*x)/3);
    if(Number.isInteger(y)&&x%2===y%2){
      if(a-x<2||a+x>=3*a-y)throw Error("packet");
      count++;
    }
  }
  for(let p=2;p<=n;p++){let e=0;while(n%p===0){n/=p;e++}if(p%3===1)D*=2*e+1;}
  if(count!==(D-1)/2)throw Error("count");
  boundary+=count;
}
if(String([repeated,mixed,boundary])!=="41553,23683,69")throw Error("census");
```
