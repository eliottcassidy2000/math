# Consecutive primes already defeat a local binary reset

The genuine consecutive-prime packet

    23741, 23743, 23747, 23753, 23761, 23767, 23773, 23789, 23801, 23813, 23819, 23827, 23831, 23833, 23857

has thirteen safe normalized half-gap appends. Before the final gap, its entire *local* right edge is binary and has nine ones. The last half-gap is 12, so the terminal value is 3. This is an unconditional prime-adjacency example of failure after a local binary reset, not a wheel survivor or conditional prime-tuple example.

On the actual tape rooted at 3 the first thirteen drivers of the same append agree with the local edge. The next three drivers are 4,3,1, giving the trace 3→1→2→1. The full normalized apex is 0 and the leading wall rooted at 2 is 1. In particular the local binary edge cannot stand in for the inherited edge: immediately beyond its endpoint the true edge is not binary and even the first repair can temporarily reverse. This is not a counterexample to Gilbreath.

The packet complements the [wheel-admissible countermodel](https://github.com/eliottcassidy2000/math/blob/57b15a0b76b10ffd8ba83968a91b3f64044d0547/research/erdos-gilbreath-wheel-admissible-right-edge-mass-collapse.md) and the [binary mass rule](https://github.com/eliottcassidy2000/math/blob/3c8255f4727a0aa0f481f4476e3cc446d8ffb115/research/lagrange-gilbreath-right-edge-binary-tail-renewal-mass.md). Adjacency and a finite history of safe appends do not themselves guarantee a fresh wall. A proof using those conditions needs extra information about how the packet joins the earlier prime tape.

```js
const packet=[23741,23743,23747,23753,23761,23767,23773,23789,23801,23813,23819,23827,23831,23833,23857];
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
const actual=[];for(let p=packet[0];p<=packet.at(-1);p++)if(prime(p))actual.push(p);
if(actual.join()!==packet.join())throw Error("not consecutive primes");
function replay(P){
 let edge=[],apices=[],old=[],trace=[];
 for(let j=0;j+1<P.length;j++){
  const x=(P[j+1]-P[j])/2;let v=x;
  if(j+2===P.length){old=edge.slice();trace=[v];}
  for(let i=0;i<edge.length;i++){const d=edge[i];edge[i]=v;v=Math.abs(v-d);if(j+2===P.length)trace.push(v);}
  edge.push(v);apices.push(v);
 }
 return {apices,old,trace};
}
const L=replay(packet);
if(L.apices.slice(0,-1).some(x=>x>1)||L.apices.at(-1)!==3||
 L.old.join()!=="1,1,1,0,1,1,1,1,0,0,1,0,1")throw Error("local");
const P=[];for(let p=3;p<=23857;p+=2)if(prime(p))P.push(p);
const F=replay(P);
if(F.apices.at(-1)!==0||F.trace.slice(13,17).join()!=="3,1,2,1"||
 F.old.slice(13,16).join()!=="4,3,1")throw Error("rooted");
```
