# Six erasures: at least 29 lanes, and the saturated 29-profile fails

In the same nine-name model as [the exact five-erasure result](https://github.com/eliottcassidy2000/math/blob/134a1d99fad558d0c9670a22b6f23b9744a8b8fc/research/gauss-elliptic-five-erasures-exact-twenty-seven-lanes.md), six erasures require **at least 29 lanes**. [Hardy's cyclic and grid witnesses](https://github.com/eliottcassidy2000/math/blob/ae7055ca2686505a42f4e801068b45f76f23fb80/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md#six-erasures-the-next-transitive-minimum-is-33) give 33. One of the five incidence profiles at 29, namely three weight-nine and six weight-ten names, is impossible. This leaves four profiles at 29; the unrestricted optimum is not yet settled.

## Incidence bound

Off a named support, the other eight names form a dimension-eight code of minimum distance seven. It needs at least 19 coordinates: [Li–Shi, Table A6](https://www.mdpi.com/2227-7390/13/15/2491) lists optimal distances six and seven at lengths 18 and 19. So at 28 lanes a name has weight at most nine; at 29, at most ten. No name has weight below seven. A name of weight seven is disjoint from every other name. Delete its sites and any other name's sites. The remaining seven are independent with distance at least seven on at most 29−7−7=15 sites. The binary Griesmer bound is 7+4+2+1+1+1+1=17, a contradiction.

For counts (a,b,c) of weights 8,9,10, the pair-intersection ceiling is

    U=36+choose(b+c,2)+choose(c,2).

This follows from the smaller support minus seven. If S=8a+9b+10c=qn+r, convex balancing gives at least n choose(q,2)+rq pair incidences. At n=28, c=0 and all ten profiles fail. Any shorter bank can be extended to 28 by adding unused distinct lane columns, so it also fails. At n=29 the survivors are:

| (a,b,c) | pair ceiling | balanced floor |
|---|---:|---:|
| (0,0,9) | 108 | 96 |
| (0,1,8) | 100 | 93 |
| (0,2,7) | 93 | 90 |
| (0,3,6) | 87 | 87 |
| (1,0,8) | 92 | 90 |

## The three nines cannot fit

In (0,3,6), the total lane load is 87 over 29 sites and both bounds are 87. Thus every lane has load three and each pair of rows meets at its own ceiling. Pin one weight-ten name R. The three nine-rows each meet R in two lanes and project to exterior words of weight seven. In the exterior, the [unique binary [19,8,7] code](https://www.mdpi.com/2227-7390/13/15/2491) parity-extends to the four-site shortening of the doubly-even extended Golay code; see [Grassl's explicit construction](https://www.codetables.de/BKLC/BKLC.php?k=8&n=19&q=2) or the direct check below. Therefore any two of the three exterior seven-words have odd inner product: adding their respective parity bit changes it by one, and the extended code is self-orthogonal.

Each pair of nine-rows has total intersection two. Their two-site supports inside R must therefore meet in exactly one site. Three pairwise intersecting distinct edges form either a star or a triangle. A star gives a lane containing all three nine-rows and R, exceeding load three. A triangle is impossible too: any other ten-row has exterior weight seven (its intersection with R is three), so by the same parity computation its inside triple meets *each* of the three edges oddly. But the three triangle edges XOR to zero. Thus the saturated profile cannot occur.

The parity argument reuses the distinction between inside and outside Gram data in the [five-erasure graph-boundary proof](https://github.com/eliottcassidy2000/math/blob/674f05484609daa95528db68fb7b1b31f6b1bdfe/research/elliptic-five-erasure-26-all-eight-saturated-gram-types.md).

```js
let pc=x=>x?1+pc(x&(x-1)):0, D=[0];
for(let i=0;i<8;i++)D.push(...D.map(x=>x^(2787<<i)));
if(new Set(D).size!==256||Math.min(...D.slice(1).map(pc))!==7||
   D.some(x=>(pc(x)+(pc(x)&1))%4))throw Error("Golay exterior");
let out=[];
for(let n of [28,29])for(let a=0;a<=9;a++)for(let b=0;a+b<=9;b++){
 let c=9-a-b;if(n===28&&c)continue;
 let s=8*a+9*b+10*c,q=Math.floor(s/n),r=s%n;
 let lo=n*q*(q-1)/2+r*q,hi=36+(b+c)*(b+c-1)/2+c*(c-1)/2;
 if(lo<=hi)out.push([n,a,b,c,lo,hi]);
}
if(String(out)!=="29,0,0,9,96,108,29,0,1,8,93,100,29,0,2,7,90,93,29,0,3,6,87,87,29,1,0,8,90,92")throw Error("profiles");
console.log(out);
```
