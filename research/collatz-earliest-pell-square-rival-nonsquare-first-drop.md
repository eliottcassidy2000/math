# Two shared clocks rule out a square first drop on the earliest double-square Pell orbit

The [earliest live Pell orbit](collatz-first-even-cooling-square-and-square-rival-pell.md) has a square chord and a square fresh one-hop rival at shortcut 6. The first strict drop, at shortcut 7, is **never itself a square**. This is an obstruction to a third *different* mark, not to another square rival entering the orbit.

In the notation of the source, z=5t and the first drop is y/2=(2025t²+65)/290. Keep the exponent k of ε=821339+9282√7830 on the unique orbit starting at (t,w)=(39,119). The square test modulo 8 permits precisely k≡1,2 mod 4; the square test modulo 23 permits precisely k≡0,3 mod 4. Neither test vetoes the family on its own, but they are disjoint on the same marked exponent. No two independent phase choices may be used.

For exact replay, the orbit can be reduced mod 290q to divide out the displayed 290: a known integer quotient modulo q depends only on its numerator modulo 290q. The orbit returns after 1160 steps at each of q=8 and q=23. The square/non-square observation has period four in both cases. There is also a separate odd-prime-only veto: q=11 permits k≡1,3 mod 5, while q=31 permits k≡0,2,4 mod 5.

```js
function check(q,period,want){
 const M=BigInt(290*q),Q=BigInt(q),sq=new Set(Array.from({length:q},(_,x)=>x*x%q));
 let t=39n%M,w=119n%M,k=0;const mask=new Set(want);
 do{
  const z=2025n*t*t+65n;
  if(z%290n)throw Error("quotient");
  const d=Number(z/290n%Q);
  if(sq.has(d)!==mask.has(k%period))throw Error([q,k,d]);
  [t,w]=[(821339n*t+29n*9282n*w)%M,(270n*9282n*t+821339n*w)%M];
  if(++k>50000)throw Error("period");
 }while(t!==39n%M||w!==119n%M);
 if(k%period)throw Error("return");
 return k;
}
if(check(8,4,[1,2])!==1160||check(23,4,[0,3])!==1160)throw Error("return length");
check(11,5,[1,3]);check(31,5,[0,2,4]);
```
