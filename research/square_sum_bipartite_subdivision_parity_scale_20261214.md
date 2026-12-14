# Parity cuts the height of bipartite square-sum subdivisions

**Exact construction.** Every bipartite n-vertex graph has an induced one-subdivision in the graph on positive integers where adjacency means that the sum is a square. Each label can be taken below **64 n²**. As n grows, the leading constant is at most **12+8√2** (~23.314), and at most **16+o(1)** when the two shores have equal size. The host bank is universal for all edge subsets of a given bipartition. This improves the [general quadratic bank](https://github.com/eliottcassidy2000/math/blob/d8ec75a306c3d339c32b564fc8e6c983dd893834/research/square_sum_subdivision_quadratic_mixed_guards_erdos_20261214.md) on bipartite originals, not on all graphs. It does not remove the subdivision or fix arbitrary prescribed labels.

The [named square-sum incidence atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-sum-availability-graceful-use-tiling-fibers.md) retains which original vertices a new site contacts. The move here is to place original shores on opposite index parities, thereby restricting the roots of every *candidate* cross edge, not just the intended edges.

## Construction and full induced check

Let the shore sizes be a,b>0, a+b=n, and use distinct indices from
```
E = {0,2,...,2a−2},      F = {1,3,...,2b−1}.
```
Write X=2a−2, Y=2b−1, M=max(X,Y), and T=(√X+√Y)². Choose an odd prime p>T+1. Give each index h the hub label A_h=4ph+1. For a cross-shore pair i<j with d=j−i, take its private port
```
B_ij = (p−d)²−A_i = p²−2p(i+j)+d²−1 .
```
Then A_i+B_ij and A_j+B_ij are respectively (p−d)² and (p+d)².

* **Positivity and height.** The port equals (p−i−j)²−4ij−1. Since p>i+j+2√(ij)+1 it is positive, and it is below p² because d<p and d≤i+j. The hub maximum is 4pM+1.
* **No same-family edges.** Hubs are 1 mod 4. Cross-shore d is odd and p is odd, so the two prescribed roots are even and every port is 3 mod 4. The families are disjoint and each within-family sum is 2 mod 4.
* **No competing cross contact.** If A_h+B_ij=s², then s is even and s≡±d mod p. The only nonnegative even lifts below 3p−d are p−d and p+d: the smaller residues d and −d are odd and 0<d<p. To obtain the strict upper bound, compare
```
(3p−d)²−(A_h+B_ij) = p(8p−4h+2(i+j)−6d).
```
For i<j, 4h−2(i+j)+6d=4h−8i+4j≤8M<8p. Thus both lifts give exactly the intended indices. This is the saving over the generic gap window: parity removes an entire intermediate translate.
* **No collisions of ports.** Equality of two port labels gives d₁²≡d₂² mod p. The two gaps are odd and less than p. The difference can only be zero and their sum cannot equal the odd prime or be as large as 2p. Hence d₁=d₂; the formula then identifies the sum of endpoint indices, and so the pair.

For a bipartite graph choose exactly those ports corresponding to its edges. If a shore is empty, the graph is independent, and labels 4i+1 work.

## Constants

Since T≤2(X+Y)=4n−6, Bertrand's postulate ([Erdős's proof](https://www.renyi.hu/~p_erdos/1932-01.pdf#page=1)) supplies a prime between 4n and 8n. With M≤2n−1, both p² and 4pM+1 are below 64n². For the leading constants choose the first prime above T+1, so p=T+o(n) by the prime number theorem, uniformly since T is between positive constant multiples of n. Set r=max(a,b)/n. Then p/n=2+4√(r(1−r))+o(1), and M/n=2r+o(1). The port bound has leading coefficient at most 16. For the hub bound use
```
8r(2+4√(r(1−r))) = 16r(1+2√(r(1−r))) ≤ 12+8√2 .
```
For the last step, put r=(1+cos θ)/2. The factor r(1+sin θ) is (1+cos θ+sin θ)²/4≤(1+√2)²/4. At r=1/2 both hub and port bounds have leading coefficient 16. This is a construction bound, not a sharp constant claim. Balanced complete bipartite graphs already need quadratically many labels just by counting the ports.

## Exact test

```js
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}
function bank(a,b){
 const X=2*a-2,Y=2*b-1,n=a+b;
 const T=X+Y+2*Math.sqrt(X*Y);
 let p=Math.floor(T+1)+1;while(!prime(p))p++;
 const A=Array.from({length:a},(_,i)=>[4*p*(2*i)+1,-1,-1]).concat(Array.from({length:b},(_,j)=>[4*p*(2*j+1)+1,-1,-1]));
 for(let i=0;i<a;i++)for(let j=0;j<b;j++){let u=2*i,v=2*j+1,d=Math.abs(u-v);A.push([(p-d)**2-(4*p*Math.min(u,v)+1),i,a+j]);}
 return {p,A};
}
let checks=0,ex=[];
for(const [a,b] of [...Array.from({length:24},(_,i)=>i+2).flatMap(n=>Array.from({length:n-1},(_,i)=>[i+1,n-i-1])),[28,28],[48,8],[8,48]]){
 const {p,A}=bank(a,b),seen=new Set();
 for(let j=0;j<A.length;j++){
  const [v,h,k]=A[j];if(v<=0||seen.has(v))throw Error(["label",a,b,p,v]);seen.add(v);
  if(v>=64*(a+b)**2)throw Error("height");
  for(let i=0;i<j;i++){let s=A[i][0]+v,q=Math.floor(Math.sqrt(s));if((q*q===s)!==(i===h||i===k))throw Error([a,b,p,i,j,s]);checks++;}
 }
 if(a+b===56)ex.push([a,b,p,Math.max(...seen)]);
}
if(checks!==1704490||String(ex)!=='28,28,223,49283,48,8,191,71817,8,48,191,72581')throw Error('fixture');
console.log({checks,ex});
```
