# Three-port height placements: exact widths and the twin-prime hole

The [height-only divisor theorem](https://github.com/eliottcassidy2000/math/blob/a3fcc0726c901c243779fde5314d31e2ae7ed407/research/mondrian-three-port-height-grid-divisors-and-semiprime-search.md) characterizes odd grid heights N with a marked three-port equal-area star. For each admissible divisor d of N² in (N/3,N), the hidden height is b=(N−d)/2 and the middle port is a=(N²/d+2N−3d)/4. Here the **integer widths and local congruences** can also be solved exactly, after which even filling the remaining hole imposes a new condition.

Put g=gcd(N,d), e=d/g, n=N/g. Because gcd(n,e)=1 and d divides N², write g=ef. Thus N=efn and d=e²f. Set u=(n−e)/2, v=(n+e)/2, so 0<u<e and v=e+u. The integers e,u,v are pairwise coprime: each pair gcd divides gcd(e,n). The three marked tile heights, in the order b,a−b,N−b, are
`efu, fuv, efv`.
Their least common multiple is A₀=efuv. At the common tile area kA₀, the widths in the same order are
`kv, ke, ku`.
Thus these are all integral-width realizations of the specified height placement, indexed by k≥1. Moreover `gcd(N,A₀)=ef=gcd(N,d)` since gcd(n,u)=gcd(n,v)=1. In the balanced semiprime case N=pq, p<q<3p, this gcd already recovers the small factor from the primitive tile area alone.

The three heights are distinct because u<e<v. Swapped-side congruence of a pair is exactly equality of its height product to kA₀. The three prohibited k values are fu, fv and fe. Since e≥3 and v>e, the primitive k=1 works unless f=u=1, in which case k=2 works. On balanced odd semiprimes, f=1, e=p, n=q, so this exception is **exactly** q=p+2.

## The natural hole has a distinct, stronger condition

Place the first tile across the bottom of a kv by N box. Place the other two immediately above it, side by side, since ke+ku=kv. The taller of these two reaches N; the shorter ends at a<N. The uncovered space is one rectangle of width ke and height fv(e−u). Its area divided by the common tile area is
`(e−u)/u`.
An integer number of equal-area filler tiles is possible only if u divides e, hence only if **u=1**. This condition is independent of k and f. For balanced semiprimes it is again the twin-prime condition, this time as a necessary area constraint for the *whole box*. Unlike the small swapped-side collision at k=1, it cannot be fixed by horizontal stretching. At u=1, the hole has the area of e−1 tiles, but filling it with noncongruent tiles is still a separate geometric problem. No perfect Mondrian tiling or SAT gadget follows.

For example, N=35 has (p,q)=(5,7), giving heights (5,6,30) and primitive widths (6,5,1); the first two are congruent, and k=2 removes that collision. The remaining hole then has the area of four of its tiles. N=55=(5)(11) has an admissible height placement but u=3: its unique allowed placement has heights (15,24,40), primitive widths (8,5,3), and the hole costs 2/3 of a tile, independent of k.

The related [two-terminal divisor-port calculation](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md) moves a boundary aspect ratio at fixed profile. Here the interior port divisor first determines the height profile, and one terminal count then certifies that its natural frame cannot be completed.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
let checked=0;
for(let N=3;N<=999;N+=2)for(let d=Math.floor(N/3)+1;d<N;d++){
 if(N*N%d)continue;
 const g=gcd(N,d),e=d/g,f=g/e,n=N/g,u=(n-e)/2,v=(n+e)/2;
 const b=(N-d)/2,a=(N*N/d+2*N-3*d)/4,H=[b,a-b,N-b],B=H.reduce(lcm);
 if(H.join()!=[e*f*u,f*u*v,e*f*v].join()||B!==e*f*u*v||gcd(N,B)!==g)throw Error("width");
 const K=[1,2,3].find(k=>new Set(H.map(h=>[h,k*B/h].sort((a,b)=>a-b).join("-"))).size===3);
 if(K!==(f===1&&u===1?2:1))throw Error("collision");
 if(Number.isInteger((e-u)/u)!==(u===1))throw Error("hole");
 checked++;
}
console.log(checked); // 264
```
