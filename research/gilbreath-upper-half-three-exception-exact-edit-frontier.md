# Exact three-exception edits in the upper Gilbreath half-band

Extend the [upper-half pair witness](https://github.com/eliottcassidy2000/math/blob/f785a8d5ef430d83f49503f63434e79bb3447929/research/gilbreath-upper-half-edit-witness-two-exceptions.md) for depths [1024,2048). With up to three exceptions, prime 993,893 has exact cost **406** and unique optimal depths **(1092,1094,1552)**. Prime 406,559 has exact cost **425** and two optimal triples, with lexicographically first depths (1133,1492,1797).

| Endpoint | Exact costs with 0/1/2/3 exceptions | Number of optimal sets |
|---|---|---|
| 406,559 | 455 / 447 / 433 / 425 | 1 / 2 / 4 / 2 |
| 993,893 | 464 / 434 / 422 / 406 | 1 / 1 / 1 / 1 |

The costs decrease strictly, so they also hold at each at-most budget. This is exact for the two named endpoints, not a minimum over all primes. Edits are hypothetically to the raw gap parities, not to prime values.

## Exact signed-superset score

Let v_x be the XOR of the two raw gap parity bits paired at offset x, 1024 apart. An output exception at low address a requires toggling the XOR at every superset x of a. Any forced mismatch costs exactly one raw flip in its own disjoint pair. The choice of constant background settles pair zero freely, so set w_0=0 and w_x=1−2v_x elsewhere. Build W(s)=sum_{x superset s}w_x with one superset transform. The triple cost is the clean cost plus

    W(a)+W(b)+W(c)−2[W(a OR b)+W(a OR c)+W(b OR c)]
                     +4 W(a OR b OR c).

This is the XOR inclusion-exclusion identity in integers and remains exact for any overlap of the named addresses. The code runs through all 178,433,024 triples at each endpoint and directly rescans the mismatch vector of every displayed witness. For fixed t, the same scoring expansion has one term for each nonempty subset of the t exceptional addresses, with coefficient (−2)^(subset size−1). No efficient search for growing t is claimed.

An optimal depth set fixes the background (choose the one that satisfies pair zero). Every nonzero mismatching pair must flip one member, with two independent choices. Hence here the unique depth triple at 993,893 gives **2^406** minimum physical repairs, and the two distinct triples at 406,559 give **2·2^425**. The differing triples cannot give the same target under opposite backgrounds, since the band has more than six positions. A named output is not a named physical edit, as in the [first-hit shadow distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md).

## Replay

```js
function setup(B){
 const z=new Uint8Array(B+1),p=[];
 for(let i=2;i<=B;i++)if(!z[i]){if(i>2)p.push(i);if(i*i<=B)for(let j=i*i;j<=B;j+=i)z[j]=1;}
 return p;
}
function exact(p,q,M){
 const at=p.indexOf(q), bit=j=>((p[at-j]-p[at-j-1])>>1)&1;
 const v=Uint8Array.from({length:M},(_,j)=>bit(j)^bit(j+M));
 const W=Int32Array.from(v,(x,j)=>j?1-2*x:0);
 let base=0;for(let j=1;j<M;j++)base+=v[j];
 for(let d=1;d<M;d*=2)for(let x=0;x<M;x++)if(!(x&d))W[x]+=W[x|d];
 const best=[base,Infinity,Infinity,Infinity], n=[1,0,0,0], addresses=[[],[],[],[]];
 function rec(order,w,ary){if(w<best[order]){best[order]=w;n[order]=0;addresses[order]=ary;}if(w===best[order])n[order]++;}
 let checks=0;
 for(let a=0;a<M;a++){const A=base+W[a];rec(1,A,[a]);
  for(let b=a+1;b<M;b++){const ab=a|b,B=A+W[b]-2*W[ab];rec(2,B,[a,b]);
   for(let c=b+1;c<M;c++){const w=B+W[c]-2*(W[a|c]+W[b|c])+4*W[ab|c];
    if(w<=best[3])rec(3,w,[a,b,c]);checks++;
   }
  }
 }
 const proof=addresses.map((S,i)=>{
    let w=0;for(let x=1;x<M;x++)w+=S.reduce((u,a)=>u^Number((x&a)===a),v[x]);
    if(w!==best[i])throw Error("direct verification");
    return S.map(x=>x+M);
 });
 return {q,best,n,proof,checks};
}
const p=setup(1000000);const got=[406559,993893].map(q=>exact(p,q,1024));
if(JSON.stringify(got)!=="[{\"q\":406559,\"best\":[455,447,433,425],\"n\":[1,2,4,2],\"proof\":[[],[1596],[1348,1566],[1133,1492,1797]],\"checks\":178433024},{\"q\":993893,\"best\":[464,434,422,406],\"n\":[1,1,1,1],\"proof\":[[],[1552],[1349,1552],[1092,1094,1552]],\"checks\":178433024}]")throw Error(JSON.stringify(got));
console.log(got);
```
