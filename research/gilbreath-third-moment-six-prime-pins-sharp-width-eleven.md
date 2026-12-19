# Sharp all-prime moment alias with six consecutive primes pinned

With the common prefix (2,3,5,7,11,13), fix the common terminal and the four gap moments of orders 0 through 3. The sharp [integer width threshold](https://github.com/eliottcassidy2000/math/blob/f4167d64837aab6247368e3f389527ddcbae207e/research/gilbreath-pascal-parity-arbitrary-prefix-pins.md) is 11. It is attained by all-prime rows with identical comparison signs, ties and parities and with apices 1 and 3. At width 11 the least common endpoint is **359**, with exactly two unordered pairs there. The tails, after the common six entries, are

* (101,137,193,229,359) versus (103,131,199,227,359);
* (101,137,193,241,359) versus (103,131,199,239,359).

The four movable top coordinates are acted on by the third-difference stencil (1,-3,3,-1). The signed gap change adds one more difference, so span and three gap moments cancel. All even top differences preserve parities inductively, and the replay checks the signs and exact apices.

## Exhaustion through 359

The moment kernel has rank one, so after exchanging the rows if needed the stencil coefficient is positive. It must equal 2 mod 4 for an apex difference of 2 because the apex is integer-linear on the shared sign sheet. All four movable entries are odd primes above 13, and the third increases by three times the coefficient, giving the finite bound 3d < e for terminal e. The replay checks 705,713 admissible increasing prime candidate pairs (the orientation is fixed by d>0) and returns exactly the two above. This extends the [first-five-pin endpoint result](https://github.com/eliottcassidy2000/math/blob/f9d079e679e26b8dc1b3fe2730f8b71bd9faed2a/research/gilbreath-third-gap-moment-sharp-width-ten-all-prime-alias.md#least-endpoint-with-the-first-five-primes-fixed).

~~~js
const P=[];for(let p=17;p<1000;p++)if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))P.push(p);
const prime=new Set(P), prefix=[2,3,5,7,11,13];let count=0,found=[];
function cmp(A,B){while(A.length>1){let D=A.slice(1).map((x,i)=>x-A[i]),E=B.slice(1).map((x,i)=>x-B[i]);if(D.some((x,i)=>Math.sign(x)!==Math.sign(E[i])))return false;A=D.map(Math.abs);B=E.map(Math.abs);}return A[0]+B[0]===4&&A[0]!==B[0]}
outer:for(const e of P){if(e<30)continue;if(e>359)break;for(let d=2;3*d<e;d+=4){let q=P.filter(p=>p<e);let a0=q.filter(x=>prime.has(x+d)),a1=q.filter(x=>prime.has(x-3*d)),a2=q.filter(x=>prime.has(x+3*d)),a3=q.filter(x=>prime.has(x-d));for(let a of a0)for(let b of a1){if(b<=a+4*d)continue;for(let c of a2){if(c<=b||c+3*d>=e)continue;for(let f of a3){if(f<=c+4*d)continue;let A=[...prefix,a,b,c,f,e],B=[...prefix,a+d,b-3*d,c+3*d,f-d,e];count++;if(cmp(A,B)){found.push({A,B,count});}}}}}}
console.log({count,found})
~~~

These tails skip primes. The calculation does not claim a counterexample to Gilbreath's conjecture.
