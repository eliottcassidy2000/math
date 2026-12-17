# Two adjacent eta first-row cells identify a 64-bit consecutive-prime triple

The [first-row inverse with an ordinary gap mark](https://github.com/eliottcassidy2000/math/blob/4b78f1a5a061dbb8f946158b1c6171d07a869cac/research/gilbreath-eta-coarse-anchor-bits-and-first-row-inverse.md) leaves open whether an anchor is needed with two adjacent reads. **No:** among triples of consecutive primes greater than 3 and below 2^64, the ordered pair of first-row eta values determines all three primes. The result uses the published computational gap bounds cited below and a small exact sieve, not a universal prime-gap conjecture. Once any such triple is located in a complete transformed first row, telescoping squared differences recovers the entire corresponding list and all its absolute-difference rows. Deep-only readouts are not covered.

## Collision inequality

For a triple p,p+g,p+g+h of odd integers, let U=g(2p+g) and V=h(2p+2g+h) be 24 times its adjacent eta values. Then
```
V/U = h/g + h(g+h)/U.
```
If a second triple q,q+g',q+g'+h' gives the same U,V, either the two gap ratios agree, or the even gaps force |h g'−h' g|≥4. In the first case write h/g=u/v in lowest terms. The same difference V−(u/v)U equals h(g+h)=u(u+v)k² where g=vk and h=uk; it fixes positive k, then U fixes p. Thus a genuine collision is in the second case. If all four gaps are at most G, positivity of both curvature terms gives
```
4 ≤ |h g'−h' g| ≤ 2G² gg'/U
  = 2G²g'/(2p+g) < G³/p.
```
Using U=g'(2q+g') gives the symmetric bound. Thus **both** starts of a genuine collision are below G³/4, not merely the smaller start. No numerical data are used in this reduction.

One can also invert in the large-start regime by checking possible first gaps up to G and the narrow rational interval for h/g. In [X,2X] a cap G=floor(X^(1/3)) on just the first two gaps is more than enough for uniqueness among triples with the cap. By telescoping and the prime number theorem, these two gaps exceed G for at most an O(log X/X^(1/3)) fraction of starts; that unconditional density bound needs no published 64-bit gap cap. This asymptotic statement uses the stated class restriction on prospective triples.

## Bootstrap the 64-bit collision cutoff

For starts in the range covered by the [exhaustively analyzed gap data](https://primegap-list-project.github.io/fully-analyzed/) use the global bound 1550 (the range and maximum are also summarized in [Visser's survey](https://warwick.ac.uk/fac/sci/maths/people/staff/visser/large_gaps_between_primes.pdf#page=22)). Both starts would then be below 930,968,750; the start of either second gap is at most 1550 higher, so the [Oliveira e Silva–Herzog–Pardi record table, Table 8](https://denisevellachemla.eu/empirical-verification-of-the-even-CG.pdf#page=18) bounds all four gaps by 282. Iterate, always checking the second gap's starting prime against the same regional table.

| valid cap G on all four gaps | both starts less than G³/4 |
|---:|---:|
|1550|930,968,750|
|282|5,606,442|
|154|913,066|
|114|370,386|
|112|351,232|
|86|159,014|

The last sieve only goes to 159,186, enough to include both successors for any remaining start. There are 14,597 triples to check and no collisions. The prime restriction matters: (7,13,29) and (13,17,31) both give the same (120,672) scaled pair, but neither list is consecutive. The [single-read collision](https://github.com/eliottcassidy2000/math/blob/4b78f1a5a061dbb8f946158b1c6171d07a869cac/research/gilbreath-eta-coarse-anchor-bits-and-first-row-inverse.md) on consecutive pairs proves one first-row read would not suffice.

```js
const G=86,U=G**3/4,N=U+2*G,m=new Uint8Array(N+1),p=[];
for(let i=2;i<=N;i++)if(!m[i]){
 if(i>3)p.push(i);
 if(i*i<=N)for(let j=i*i;j<=N;j+=i)m[j]=1;
}
const seen=new Set();
for(let i=0;i+2<p.length&&p[i]<=U;i++){
 const [a,b,c]=p.slice(i,i+3), k=[b*b-a*a,c*c-b*b].join();
 if(seen.has(k))throw Error(k);
 seen.add(k);
}
if(seen.size!==14597)throw Error(seen.size);
```
