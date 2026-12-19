# Same mod-4 runs classify single-omission parity and certify 54,354 mergers

The [13-omission integer reunion](https://github.com/eliottcassidy2000/math/blob/79da3bd8a09cce741c98ee896f6488799837a5c7/research/gilbreath-thirteen-single-omission-edges-merge-exactly.md) and the [persistent parity front against the unedited tape](https://github.com/eliottcassidy2000/math/blob/f846eb8a0c98f877f844b080a17bbbdf349b3fb5/research/weil-gilbreath-single-omission-parity-front-never-rejoins.md) are compatible. In fact consecutive same-mod-4 runs classify **all** pairs of single omissions with matching parity, and certified binary cooling converts those parity classes into exact integer mergers within a uniform finite horizon.

## Exact parity classification

Start from the same odd prime 3, delete two different interior indices e<f in separate copies, and compare at any common original endpoint strictly after f. Encode each odd prime by its residue mod 4 as one bit. The two equal-length retained residue lists agree precisely when the original list is constant on [e,f]: between these indices one comparison uses the original residue at i and the other at i+1; outside they agree automatically. The half-gap parity list is the successive XOR of that residue list. Since both tapes retain the first residue, equality of half-gap parity is equivalent to equality of the lists. Finally the parity of the entire right edge is a triangular invertible transform of the half-gap parity list: each depth has coefficient one on the oldest previously unseen input in its right-ending dependency interval. Thus two single deletions in different runs never have the same integer right edge at a common later endpoint.

## Cooling converts parity to integer equality

Suppose both deletion tapes are globally binary at depth D on a common observed finite window of prime endpoints. For every depth at least D the two rows then agree, because the full parity rows agree and from D onward their values are binary. At shallower depths, the right-edge cells agree once their dependencies lie strictly after the latest merged gap. If the larger original omission index is f, the common endpoint at original index f+D+1 suffices: the distance between the last gap and the latest merged gap is D. Equality then persists under all further common appends, irrespective of later primality or binary-wall behavior.

Apply the [million-range single-deletion cooling certificate](https://github.com/eliottcassidy2000/math/blob/50eb29519d1b59d6b45d306bda5289ad1f72a6d3/research/fermat-gilbreath-million-prime-wall-sparse-deletion-cone-certificate.md) with D=114. Restrict to runs whose conservative common endpoint f+115 still lies in the finite range, and exclude the four individually hot-wall omissions 5, 7, 11 and 23. This counts **20,133** nontrivial classes, containing 53,429 choices of omission and **54,354** unordered pairs proved to reach exactly the same integer edge with a cold wall through their merger. The largest counted class has size 13; its uniform deadline prime 243,167 is later than the sharper observed merger at 242,069. Classes near the finite right endpoint are left out of this count, not claimed to fail. The exact parity classification is unconditional, but this finite cooling argument does not establish infinitely many actual integer mergers.

```js
const result=(()=>{
const X=1e6,s=new Uint8Array(X+1),P=[];
for(let p=3;p*p<=X;p+=2)if(!s[p])for(let j=p*p;j<=X;j+=2*p)s[j]=1;
for(let p=3;p<=X;p+=2)if(!s[p])P.push(p);
let count=0,del=0,eligible=0,largest=0,ex=[],pairs=0;
const banned=new Set([5,7,11,23]);
for(let e=1;e<P.length-1;){let f=e;while(f+1<P.length-1&&(P[f+1]&3)===(P[e]&3))f++;
 const n=f-e+1-[...banned].filter(p=>p>=P[e]&&p<=P[f]).length;
 if(n>=2&&f+115<P.length){++count;del+=n;pairs+=n*(n-1)/2;if(n>largest){largest=n;ex=[];}if(n===largest)ex.push([P[e],P[f],P[f+115]]);}
 if(n>=2)eligible++;
 e=f+1;
}
return {N:P.length,count,del,pairs,eligible,largest,ex};})();
if(result.count!==20133||result.del!==53429||result.pairs!==54354||result.largest!==13) throw Error(JSON.stringify(result));
console.log(result);
```
