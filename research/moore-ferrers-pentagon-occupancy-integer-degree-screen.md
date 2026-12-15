# Pentagon occupancy sharpens two Moore observation bounds

A hexagon-free remainder can keep pentagons. But there is a cost for letting three-step paths use the same endpoints as two-step paths: each such overlap consumes one of a limited bank of pentagons. Accounting for that cost, together with [integral spectral credit](https://github.com/eliottcassidy2000/math/blob/8fb6ba04de7ff586eb6851ddcff15303cd5c926e/research/moore-observation-integral-spectrum-and-pentagon-wall_20261215.md), raises the Hoffman–Singleton observed-read lower bound **17 to 18**, and the conditional degree-57 observed-read lower bound **2336 to 2337**. It also narrows the conditional first imposed budget 51 to **716–777 surviving sites**; it supplies no 51-pin repair.

## The extra endpoint charge

Let a graph of order m and maximum degree at most 57 have no cycles of lengths 3,4,6. At a root v of degree d, the endpoints of nonbacktracking length-two walks are distinct. The endpoints of length-three walks are likewise distinct, and the second and third shells both avoid the root and its neighbors. A shared length-two and length-three endpoint makes a pentagon; the two paths cannot meet internally, since such a meeting would give a triangle. Each pentagon at v contributes two such overlaps.

Partition the distance-two vertices into branches according to their unique neighbor of v. Between two such branches there can be at most one edge: edges sharing an endpoint create a square, and two disjoint edges close a hexagon via the branch centers. Each pentagon at v uses one such edge. Thus the number of occupied endpoints contributed by both shells is at least

    P3(v) + max(0, sum_(u~v)(degree(u)−d)),

where P3 denotes the length-three count. The sharper term is not a ban on pentagons; it charges length-two endpoint demand above the pentagon capacity of the root.

## Exact integer-degree certificate

Fix a threshold j in 1,...,57. Sum the maximum only at roots of degree at most j, replacing it at those roots by its argument. Edges whose endpoints lie on the same side contribute zero to this replacement. An undirected edge of degrees d<=e then contributes

    C_j(d,e) = 2(d−1)(e−1) + [d<=j<e](e−d)

to the lower bound for the total corrected endpoint count. Define S=3j²−j and I=−2j³−j²+j. The exact certificate is C_j(d,e) >= 2S+I/d+I/e, verified below by integer arithmetic for all 94,221 triples. Summing over edges gives the lower bound S sum d + I m, since I is negative and isolated vertices only weaken it. After also counting the roots and their neighbors, with E=2(number of edges),

    m² >= (S+1)E + (I+1)m.

At j=10 and m=914 the integer spectral credit yields E>=9440. The right side is 837,694, larger than 835,396. By heredity the degree-57 survivor cap drops to 913. At j=3 and m=33 in Hoffman–Singleton the spectral credit yields E>=122, so 25*122−59*33=1103>1089. Hence the survivor cap is 32. An observer's all-unchanged transcript deletes one site per read, giving the two bounds. These statements are for the guard graph, not the sextic.

At the conditional imposed budget 51, combine the new inequality at j=floor(E/m) with the earlier [rooted overlap screen](https://github.com/eliottcassidy2000/math/blob/6c8ce42d2127b4657c0946c4255f07911281e6bf/research/moore-57-ferrers-48-to-56-pin-bound.md) and [mover/survivor zero-cut spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/9c1dfd564ee17cddeabc2bf5165985a053b11bc0/abstract-concepts/moore-independent-mover-schur-complement.md). The exact replay permits only all-moved configurations with 716–777 survivors and largest overlap 6–12. The cap on overlap and the bounds on survivor degree used in this replay are necessary, not sufficient.

```js
let checks=0;
for(let j=1;j<=57;j++)
for(let d=1;d<=57;d++)for(let e=d;e<=57;e++){
 const S=3*j*j-j,I=-2*j**3-j*j+j;
 const C=2*(d-1)*(e-1)+(d<=j&&e>j?e-d:0);
 if((C-2*S)*d*e<I*(d+e))throw Error([j,d,e]);
 checks++;
}
const section=[];
for(let k=2;k<=51;k++)for(let t=2;t<=Math.min(k,23);t++)for(let m=1;m<=913;m++){
 let s=51-k,D=58*k+s-3250+m;
 if(D<Math.max(Math.ceil(k*(k-1)/t),t*(k-t)+t-1))continue;
 const ceilHalf=(x,y)=>2n*((BigInt(x)+2n*BigInt(y)-1n)/(2n*BigInt(y)));
 const e2=[BigInt(6*m),ceilHalf(8*m*m-8*m*(400-k),400-k),
   BigInt((57-k)*m-Math.min(57*s,s*m)+6*D)]
   .reduce((x,y)=>x>y?x:y);
 const E=e2+(e2&1n), M=BigInt(m),j=E/M;
 if(M**3n+E*M*M+E*(E-M)**2n>M**4n)continue;
 if((3n*j*j-j+1n)*E+(1n-2n*j**3n-j*j+j)*M>M*M)continue;
 section.push([k,t,m]);
}
console.log(JSON.stringify({checks,count:section.length,range:[0,1,2].map(i=>[Math.min(...section.map(x=>x[i])),Math.max(...section.map(x=>x[i]))])}));
```
