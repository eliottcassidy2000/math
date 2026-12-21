# Every prime-wheel repair of the eight-gap span model needs 3, 5, and 7

[Kaczynski's finite span theorem](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) verifies that the wheel {3,5,7} suffices from prime 3 through the million-prefix panel, and that its own two-prime subwheels fail. The necessity strengthens to **arbitrary prime wheels**: each successful wheel must contain each of 3, 5 and 7. Larger primes cannot replace any of them. This strengthened necessity still holds if the endpoint span is required to be exact, not merely an upper bound.

The rule for a wheel prime q is the stated one: a hypothetical endpoint x is allowed if x=q or q does not divide x. Use these hypothetical eight-endpoint vectors, keeping the old true prime prefix:
```
missing q   old end   eight hypothetical endpoints          normalized bottoms
3           3         5 7 9 11 13 19 23 29                 1 0 0 0 0 2 1 1
5           3         5 7 13 17 19 23 25 29                1 0 2 1 0 1 0 1
7           19        29 31 37 41 43 47 49 53              2 2 0 1 1 1 1 1
```
End 29 is the actual eighth successor from 3; end 53 is the actual eighth successor from 19 (23,29,31,37,41,43,47,53). So the corresponding half-spans are exactly 13 and 17. In each row the hypothetical endpoints are all primes except the single prime square q². The square is not excluded by **any** prime other than q, so a wheel omitting q accepts the vector even if it contains all other primes. Every appended normalized bottom above 1 violates the leading-one test. The first two examples even have true-prime final endpoints and only one composite marked site; testing the final endpoint for primality cannot fix them.

This is a necessity theorem for the coarsened finite model, not a claim that these are actual prime gaps or that the wheel suffices to prove Gilbreath indefinitely.

## Literal replay

```js
const rows=[[3,3,[5,7,9,11,13,19,23,29],[1,0,0,0,0,2,1,1]],[5,3,[5,7,13,17,19,23,25,29],[1,0,2,1,0,1,0,1]],[7,19,[29,31,37,41,43,47,49,53],[2,2,0,1,1,1,1,1]]];
function append(E,x){const v=[x];for(const y of E){x=Math.abs(x-y);v.push(x);}return v;}
const P=[];
for(let p=2;p<=53;p++)if(P.every(q=>p%q))P.push(p);
for(const [q,start,endpoints,expected] of rows){
 const n=P.indexOf(start),e0=P[n+8];
 if(e0!==endpoints.at(-1)||endpoints.filter(p=>!P.includes(p)).join()!==String(q*q))
  throw Error("span or marked sites");
 let E=[],r=3;
 for(let i=P.indexOf(3)+1;i<=n;i++){E=append(E,(P[i]-r)/2);r=P[i];}
 const B=[];for(const z of endpoints){E=append(E,(z-r)/2);B.push(E.at(-1));r=z;}
 if(B.join()!==expected.join()||Math.max(...B)<=1)throw Error("literal fold");
}
```
