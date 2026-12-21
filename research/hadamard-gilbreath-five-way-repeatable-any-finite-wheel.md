# A repeatable five-way difference register on any finite wheel

Keep the [primitive five-way fiber](https://github.com/eliottcassidy2000/math/blob/be889ae7313cd9d565c917dbe1e91771880745a1/research/hadamard-gilbreath-wheel1155-first-primitive-five-global-phase.md) with the [common four-gap history 2154](https://github.com/eliottcassidy2000/math/blob/4c7f6ff9ceea95ebb673a12a44d43ae841438eef/research/euler-wheel1155-five-way-history-common-lift-classification.md), which yields marked state (1066,4,1,3,0). Write F for the union of the offsets visited by the five alternatives and the common history. Its physical positions are

    -24, -20, -18, -8, 0, 6, 10, 16, 18, 22, 28, 30, 36, 42, 46, 48, 52, 58, 60, 66, 70, 72, 76.

**Claim.** On any finite squarefree odd wheel W divisible by 1155, all sites of this exact template can be included in one repeatable fourth-row observation class at the sharp cap J(W), where J(W) is the largest gap of the cyclic reduced-residue list. Per W half-span the resulting independent product has 5^A alternatives, where A=product over primes p dividing W/1155 of (p−nu_p(F)), with nu_p(F) the number of classes met by F mod p.

The union is admissible: for 3,5,7,11,13,17,19,23 the cardinalities are respectively 2,4,6,10,12,16,15,17, and larger primes exceed its size 23. Thus CRT gives exactly A marked start classes mod W, all lifting 1066 mod 1155. In the half-span coordinate, distinct consecutive template starts are at least 1155 apart, so the trim interval [−12,38] around any start is disjoint from all its neighbors.

At each site fix the history 2154 and choose any of the five branches. The histories have length four, so they reset every incoming four-driver register before the five-way region regardless of how the connector reached them. The five alternatives have identical outgoing four-driver state and observation and the same length and span. Connect their fixed endpoint to the beginning of the next history by a fixed path at cap J(W), for example the complete allowed stepping stones, or greedily choosing the farthest next allowed point before the target. This works since both endpoints are wheel-allowed. The trimmed history and branch gaps are at most 5, while J(W)>=7 by monotonicity under inclusion of wheels. Hence every choice independently keeps the same observation and restores the marked state each period.

Any full-period crossing must traverse the largest reduced-residue gap in the half-span coordinate (multiplying by 2 here just translates the reduced-residue set since 2 is a unit). It cannot do so below J(W). The cap is therefore sharp, even for an unconstrained full-period carrier. For three small wheels there is one site per period; the shortest period with the stipulated history uses the farthest-jump connector:
    
    W       local residue   cap    period gaps
    1155    1066            7      211
    15015   7996            11     1540
    255255  38026           13     22466

Adding 19 gives four sites per period; adding 23 after 19 gives 24. Each count is for this explicit template, not an upper bound over all possible histories. Nor does divisibility on a fixed wheel make an infinite periodic tape prime.

```js
const F=new Set([-24,-20,-18,-8,0]),T=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
for(const word of T){let x=0;for(const c of word)F.add(x+=2*Number(c));if(x!==76)throw Error("span");}
let result=[];for(const P of [[3,5,7,11],[3,5,7,11,13],[3,5,7,11,13,17]]){
 const W=P.reduce((a,b)=>a*b,1), ok=x=>P.every(p=>x%p);
 const starts=[];for(let p=1066;p<W;p+=1155)if([...F].every(x=>ok(p+x)))starts.push(p);
 if(starts.length!==1)throw Error("phase");const p=starts[0];
 let last=0,J=0;for(let i=1;i<=W;i++)if(ok(p+2*i)){J=Math.max(J,i-last);last=i;}
 let k=0;for(let i=38;i<W-12;){let j=Math.min(W-12,i+J);while(!ok(p+2*j))j--;if(j<=i)throw Error("bridge");i=j;k++;}
 result.push([W,p,J,k+17]);
}
if(JSON.stringify(result)!==JSON.stringify([[1155,1066,7,211],[15015,7996,11,1540],[255255,38026,13,22466]]))throw Error("periods");
```
