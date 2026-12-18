# Odd deficits in the second balanced pair-XOR band

The [even-deficit result](https://github.com/eliottcassidy2000/math/blob/38038c1b512c481603fad93b7425d179b676c05d/research/riemann-gilbreath-pair-xor-balanced-even-deficit-second-band.md) and the [first odd boundary](https://github.com/eliottcassidy2000/math/blob/27317b98f27e3fba41959c8e58432e44c7166c49/research/gilbreath-pair-xor-balanced-first-extra-omission.md) admit the same sharp law across the odd-deficit interval. With even shore sizes s+s and odd deficit b satisfying s−1≤b≤floor((4s−5)/3), the required cut distance is 4s−4−b and the exact count of omissions is **sb/2 + b+2−s**. The upper bound on total omitted degree in the even-deficit proof is parity independent. Its largest candidate is s(b−2)+2(b+2) in this range.

## Exact construction
Let α=(b+1)/2 and β=α+1. Omit K_(β,α) across the shores, giving high degrees α and β. The leftover shore sizes are m=s−β and m+1. Put a clique on each leftover shore. To reach degrees α−2 and β−2 on those shores, each vertex would nominally need r=b+1−s cross edges, but there is one more vertex on the second shore. First join two m-site leftovers by an r-regular bipartite graph (take r cyclic shifts). Join the extra vertex to exactly r short-shore vertices. Delete a matching on those same r short-shore vertices from its clique, canceling precisely the additional edge at each affected vertex. This is possible because r is even and 0≤r≤m by the bounds on b. Now high/high mixed pairs have the favorable subtraction of two in their cut; all other mixed pairs pass directly.

For larger cuts with smaller side size q, the uniform upper bound β on omitted degree gives kept size at least q(2s−q−β). On 4≤q≤s the minimum is at 4 or s. For s≥10 both meet 4s−4−b: the needed inequalities are b≤4s−18 and b≤2s−7−6/(s−2), implied by b≤(4s−5)/3. At s=8 only the new interior case b=9 needs checking; its exact cut distance is 19 with 39 omissions, so **81 reads** correct nine lies. Other small cases coincide with the previously checked boundary b=s−1.

```js
console.log(((s,b)=>{const A=(b+1)/2,B=A+1,m=s-B,r=b+1-s;let H=[];
for(let i=0;i<B;i++)for(let j=0;j<A;j++)H.push([i,s+j]);
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(!(i<r&&i%2===0&&j===i+1))H.push([B+i,B+j]);
for(let i=0;i<=m;i++)for(let j=i+1;j<=m;j++)H.push([s+A+i,s+A+j]);
for(let i=0;i<m;i++)for(let j=0;j<r;j++)H.push([B+i,s+A+(i+j)%m]);
for(let i=0;i<r;i++)H.push([B+i,s+A+m]);
const pop=u=>{let k=0;for(;u;u&=u-1)k++;return k};let K=Infinity;for(let S=0;S<1<<(2*s-1);S++){let a=pop(S&((1<<s)-1)),b=pop(S>>s);if(a%2&&b%2)K=Math.min(K,(a+b)*(2*s-a-b)-H.filter(([i,j])=>((S>>i)^(S>>j))&1).length);}
return {s,b,omitted:H.length,dist:K};
})(8,9))
```
